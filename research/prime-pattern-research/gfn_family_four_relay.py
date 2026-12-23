"""Reassign whole field pairs, then replay the packed dispatch on physical sectors."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_aligned_octet_reuse import simulator
from gfn_discovery_shift_order import half_field, schedule
from gfn_family_column_slots import LOW, assign, audit_epoch
from gfn_family_column_waves import traffic
from gfn_family_four_fifo import guarantees, image, packed, select
from gfn_family_four_handoff import epochs


def pair(row, tile, field, action):
    indices = [b for b, word in enumerate(row) if word & 3 == action
               and half_field(word)//2 == 11*tile+field]
    assert len(indices) == 2
    return indices


def exchange(control, moves):
    trial = [row.copy() for row in control]
    changed = set()
    for action, first, second in moves:
        a, b = first[0], second[0]
        left = pair(trial[a], *first[1:], action)
        right = pair(trial[b], *second[1:], action)
        for i, j in zip(left, right, strict=True):
            old, new = trial[a][i], trial[b][j]
            trial[a][i] = (old & ~LOW) | (new & LOW)
            trial[b][j] = (new & ~LOW) | (old & LOW)
        changed.update((a, b))
    staged = [assign(row) if e in changed else select(row) for e, row in enumerate(trial)]
    clean = [audit_epoch(old, new) for old, new in zip(trial, staged, strict=True)]
    for before, after in zip(control, clean, strict=True):
        assert all((x ^ y) & 0xff000003 == 0 for x, y in zip(before, after, strict=True))
    assert schedule(clean)[0] == schedule(control)[0]
    return staged, clean


def panels():
    # Inverse endpoint with tile three traded for tile two, then its forward mirror.
    inverse = [(2, (1+11*k, 3+10*k, 0), (2+11*k, 2+10*k, 2)) for k in range(11)]
    forward = [(1, (10+11*k, 6+10*k, 9), (9+11*k, 7+10*k, 2)) for k in range(11)]
    tail = [(1, (140, 124, 9), (139, 125, 2))]
    return {
        "control": [],
        "regular": inverse+forward,
        "first": inverse[:1],
        "last": tail,
        "both": inverse[:1]+tail,
    }


def row_cap(middle, before, after):
    """Count rows if both same-row endpoint fragments were free."""
    return sum(512*middle + (511-row)*before + row*after < 512*96 for row in range(512))


def phase_bound():
    """Three MiB, phase order. See the pool definition and proof in the note."""
    # Multiplicity, direction, intervening halves, endpoint surplus, observed hits.
    cases = [
        (1, 2, 81, 16, 3728),
        (10, 2, 83, 16, 2980),
        (11, 1, 84, 16, 2730),
        (2, 2, 83, 14, 3646),
        (1, 1, 84, 14, 3276),
        (1, 1, 82, 14, 4096),
    ]
    credit = observed = slack = 0
    for runs, action, middle, surplus, baseline in cases:
        deltas = []
        for x in range(surplus-4+1):
            ends = (surplus, 5+x) if action == 2 else (4+x, surplus)
            hits = 2*(4+x)*row_cap(middle, *ends)
            deltas.append(hits - 1024*x - baseline)
        print("Middle, surplus, gain limit at zero and positive displacement",
              middle, surplus, deltas[0], max(deltas[1:]))
        assert max(deltas[1:]) <= 0 <= deltas[0]
        if middle != 82:
            # Charge 180 lost read hits per displacement outside the last
            # forward pool. Only the first inverse pool needs any allowance.
            slack += runs*max(gain-deltas[0]+180*x for x, gain in enumerate(deltas))
        credit += runs*deltas[0]
        observed += runs*baseline
    tail = [2*x*row_cap(93, 4, x) for x in range(11)]
    print("Credit, tail, total sectors saved at most", credit, tail, 2*(credit+max(tail)))
    assert observed == 78222 and credit == 114 and max(tail) == 1028
    # At most six long endpoint jobs on the last side. Every other
    # recovered long miss needs at least one paid displacement.
    recovered = [min(x, 6) + (credit+bonus+slack)//180 for x, bonus in enumerate(tail)]
    print("Slack, phase-4 recoveries allowed by phase-3", slack, recovered)
    assert slack == 56 and max(recovered) == 8
    return 2*(credit+max(tail)), 2048*max(recovered)


def physical(plan):
    """Feed the packed table to the independent C++ linked-list cache."""
    source = simulator().split("int main()")[0] + r"""
int main() {
    check_cache();
    placement = 2;
    verify_map();
    uint32_t table[40][152];
    while (std::fread(table, sizeof(table), 1, stdin) == 1) {
        Schedule plan(142);
        for (int e=0; e<142; ++e) {
            auto& wave = plan[e];
            int tile = table[8][e] >> 24;
            if (tile != 255) wave.carry = tile;
            for (const auto& block : table) {
                const auto word = block[e];
                require(int(word >> 24) == (&block < table+8 ? 255 : tile));
                const int role = word & 3;
                if (!role) continue;
                require(role == 1 || role == 2);
                const int offset = (word & 0x00ffe008u) << 1;
                const int field = (block[142] >> (4*((word>>2)&1))) & 15;
                require(field == (offset/16384)%fields);
                const int job = (offset/16384)*2 + (offset%16384)/16;
                require(physical(sector_id(job,0,0,true))*8 == offset);
                (role == 1 ? wave.forward : wave.inverse).push_back(job);
            }
        }
        for (Order order : {Order::phase, Order::striped}) {
            for (int size : {6,7,8}) {
                const auto counts = replay_retimed(plan,size*mib/2,order,Index::physical);
                require(counts.requests == 6*image+4*mib+rows*(fields+1));
                std::printf("%d ", counts.fills+counts.drains);
            }
        }
        std::puts("");
    }
}
"""
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/"cache"
        run(["clang++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-Werror",
             "-Wno-unused-function", "-Wno-unused-const-variable", "-x", "c++", "-", "-o", binary],
            input=source, text=True, check=True, timeout=20)
        data = b"".join(packed(staged) for staged in plan)
        out = run([binary], input=data, capture_output=True, check=True, timeout=45)
    return [list(map(int, row.split())) for row in out.stdout.splitlines()]


def study():
    upper3, upper4 = phase_bound()
    control = epochs()
    baseline = traffic(control)
    floors = guarantees(control)
    # Cold input and dirty output, draws plus a cold draw on wrap. The 11
    # wrap jobs have to cross the whole sweep and miss even at 4 MiB.
    minimum = (2*2816+128+2*11)*1024 + 512
    assert baseline[0] == minimum + 2*((467-11)*1024-78222)
    print("Sectors floor, maximum saving by case in us", minimum,
          [(n-minimum)/10000 for n in baseline])
    confirm = []
    expected = []
    for name, moves in panels().items():
        staged, clean = exchange(control, moves)
        kept = guarantees(clean)
        prices = traffic(staged) if moves else baseline
        delta = [a-b for a, b in zip(baseline, prices, strict=True)]
        assert delta[0] <= upper3 and min(prices) >= minimum
        if delta[0] >= 0:
            assert delta[2] <= upper4
        qualifies = min(delta) >= 0 and max(delta) > 0 and kept[5] > floors[5]
        print(name, image(staged), "kept", kept, "sectors saved", delta, "gate", qualifies)
        assert qualifies == (name == "both")
        confirm.append(staged)
        expected.append(prices)
    assert physical(confirm) == expected
    print("Independent complete physical sector replays", len(confirm)*6)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all schedule checks")
    study()
