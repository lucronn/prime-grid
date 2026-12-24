"""Check the connected SM75 images and count warp paths at immediate arrival."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import re
from struct import pack

from gfn_discovery_direct_paths import target, visit
from gfn_discovery_middle_reuse_sass import ROW, SYMBOLS, _profile
from gfn_discovery_parity_work import paths as exterior, role_counts
from gfn_family_column_connected import EXPECTED
from gfn_family_column_ordinal import MIDDLE_DIGEST
from gfn_family_ordinal_native import resident
from gfn_family_ordinal_t4 import sections
from gfn_family_peer_link import PACKED, TABLE, rows, sources
from gfn_family_wide_native import tally
from gfn_skip_counts import instructions, opcode


# Pin the complete text, including scheduling fields, before using path indices.
PEER = {
    False: {
        1: "024aa2b5d75eaf15fc51f3f4b2e6665208a9d5edc7eb4e3c7197b10d69f9994f",
        3: "5156f81dc049dc62a058a3571c059c43668f308a0de3d9ea16681cb9320ba0ac",
    },
    True: {
        1: "d4e613d3bc1393885978c3d7f6ad5b1db530eea5d3a21a3d1dd04612ea4bc38c",
        3: "5e2f4af0161778c4c9d134708b75da5a8ffff22c9889013df5e78700111bf94e",
    },
}


def read(folder, fenced):
    data = sources(fenced)
    for name, source in data.items():
        assert (folder/name).read_text() == source
    table = rows(data[PACKED])
    expected = b"".join(pack("<152I", *row) for row in table)
    expected += b"".join(pack("<143I36x", *row) for row in rows(data[TABLE]))
    assert len(expected) == 48_640
    files = [sections(path.read_bytes()) for path in folder.glob("*.cubin")]
    assert len(files) == 3
    assert sum(f.get(".nv.constant3") == expected for f in files) == 1
    listing = (folder/"assembly.txt").read_text()
    blocks = {part.split()[0]: part for part in listing.split("Function : ")[1:]}
    code = instructions(listing, False, kernel_count=29)
    assert code == instructions((folder/"second.txt").read_text(), True, kernel_count=29)
    compiler = (folder/"compiler.txt").read_text()
    resources = (folder/"resource.txt").read_text()
    assert "48640 bytes cmem[3]" in compiler
    timing, hashes, registers = {}, {}, {}
    for name, lines in code.items():
        records = ROW.findall(blocks[name])
        assert len(records) == len(lines)
        blob = b"".join(int(word, 16).to_bytes(8, "little") for row in records for word in row[2:])
        image, = [f for f in files if ".text."+name in f]
        assert image[".text."+name] == blob
        hashes[name] = sha256(blob).hexdigest()
        timing[name] = [(int(hi, 16)>>41 & 15, int(hi, 16)>>52 & 63) for _, _, _, hi in records]
        if not name.startswith("_ZN8resident"):
            continue
        match = re.search(rf"Function {name}:\s+REG:(\d+) STACK:0 SHARED:0 LOCAL:0\b", resources)
        assert match
        count = int(match[1])
        assert 0 < count <= 64
        entry = compiler.split("Function properties for "+name+"\n")[1].split("Compiling entry")[0]
        assert "0 bytes stack frame, 0 bytes spill stores, 0 bytes spill loads" in entry
        assert f"Used {count} registers, used 3 barriers" in entry
        bias = 568 if "4peer" in name else 24888
        assert image[".nv.constant2."+name] == pack("<QQ", bias, 1<<31)
        registers[name] = count
    assert len(registers) == 4
    print("Fenced, verified entries, packed tables, registers", fenced, len(code),
          sha256(expected).hexdigest(), list(registers.values()))
    return table, blocks, code, timing, hashes


def polling(table):
    """Reconstruct actual polling warps and lanes directly from the 152-word rows."""
    warps = loads = releases = 0
    for b, row in enumerate(table):
        for word in row[1:142]:
            high, low = table[(word>>8) & 31][144:146]
            releases += bool(low & 256)
            mask = ((high<<8) | (low & 255)) & ~(1<<b)
            warps += bool(mask & 255)+bool(mask >> 8)
            loads += mask.bit_count()
    assert (warps, loads, releases) == (6193, 135301, 4449)
    return warps


def peer(lines, timing, table, fenced):
    """Count issued warp paths, including predicated sites, for a single pipeline."""
    polls = polling(table)
    delta = 5 if fenced else 0
    end = 2018+delta
    assert lines[47].startswith("@!P0 STG.E.SYS") and "0x280" in lines[44]
    assert [i for i in range(114) if lines[i] == "BAR.SYNC 0x0"] == [43, 56, 107]
    assert opcode(lines[82]) == "ATOM.E.ADD.STRONG.GPU"
    assert opcode(lines[90]) == "LD.E.STRONG.GPU"
    assert [target(lines[i]) for i in (6, 17, 21, 24, 32, 50, 60, 94)] == [42, 42, 33, 42, 42, 52, 101, 101]
    assert [target(lines[i]) for i in (118, 122, 144)] == [159+delta, 157+delta, 157+delta]
    assert lines[121] == lines[158+delta] == "BAR.SYNC 0x0"
    assert [opcode(lines[i]) for i in range(136, 139)] == ["MEMBAR.ALL.GPU", "ERRBAR", "STG.E.STRONG.GPU"]
    load = 149 if fenced else 147
    back = load+(7 if fenced else 8)
    assert opcode(lines[load]) == "LDG.E.STRONG.GPU"
    assert opcode(lines[load+1]) == "ISETP.GE.U32.AND"
    assert target(lines[back]) == load and opcode(lines[back]) == "BRA.U"
    assert target(lines[back+1]) == back-4
    if fenced:
        assert target(lines[151]) == 158
        assert lines[158:162] == ["BSYNC B0", "MEMBAR.ALL.GPU", "ERRBAR", "CCTL.IVALL"]
    else:
        assert lines[149] == "CCTL.IVALL" and target(lines[150]) == 157
    assert target(lines[162+delta]) == 810+delta and target(lines[164+delta]) == end
    assert lines[end] == "BSYNC B0" and target(lines[end+8]) == 114
    routes = {"I": [162], "F": [162, 817], "C": [169], "seed": [],
              "skip": [174], "idleI": [162, 819], "idleC": [164]}
    weights = role_counts([row[:142] for row in table])
    assert weights.pop("entry") == 1280
    weights["seed"] = weights.pop("B")//16
    weights["skip"] = 15*weights["seed"]
    assert weights.keys() == routes.keys()
    counts = Counter()

    def add(start, stop, n):
        for i in range(start, stop):
            counts[i] += n

    # The two 320-lane root groups have 78 live banks. Warp 1 takes both branches.
    add(0, 7, 1280)
    add(7, 18, 800)
    add(18, 22, 780)
    add(22, 25, 9*78)
    add(25, 33, 8*78)
    add(33, 42, 2*78)
    # Clear the local word, then one cooperative reset with one grid poll.
    add(42, 51, 1280)
    add(52, 61, 1280)
    add(61, 95, 40)
    add(101, 104, 1280)
    add(107, 114, 1280)
    # Dispatch, gather, three mask readers per block and the acquire path.
    add(114, 119, 142*1280)
    add(119, 123, 141*1280)
    add(123, 145, 141*3*40)
    add(145, 152 if fenced else 151, polls)
    if fenced:
        add(158, 162, polls)
    add(157+delta, 159+delta, 141*1280)
    for role, jumps in routes.items():
        path = visit(lines, 159+delta, end+1, [j+delta for j in jumps])
        for i in path:
            counts[i] += weights[role]
    add(end+1, end+4, 142*1280)
    add(end+4, end+9, 141*1280)
    total = (counts.total(), sum(n*timing[i][0] for i, n in counts.items()),
             sum(n for i, n in counts.items() if timing[i][1]))
    # Independent difference count. Three selector visits move across the barrier.
    baseline_grid = 141*(16*1280+34*40)
    peer_reset = 19*1280+34*40
    branch = 11 if fenced else 6
    handoffs = 141*(6*1280+22*120)+branch*polls
    assert total[0] == 87_525_014-baseline_grid+peer_reset+handoffs
    retry = tally(range(load, back+1), timing)
    detour = tally(range(back-4, back+2), timing)
    return total, retry, detour


def compare(folder, fenced):
    table, blocks, code, timing, hashes = read(folder, fenced)
    middle = _profile(blocks[SYMBOLS["B"]])
    assert middle["hash"] == MIDDLE_DIGEST
    mid = tuple(middle[k] for k in ("visits", "spacing", "waits"))

    def select(prefix):
        name, = [k for k in code if k.startswith(prefix)]
        return name

    def outside(prefix):
        name = select(prefix)
        return exterior(code[name], timing[name])

    base, trial, exits = [], [], []
    for factor in (1, 3):
        normal = select(f"_ZN8resident8pipelineILi{factor}")
        local = select(f"_ZN8resident4peerILi{factor}")
        assert hashes[normal] == EXPECTED[f"S{factor}"] and hashes[local] == PEER[fenced][factor]
        base.append(resident(folder, code[normal], timing[normal], False)[0])
        trial.append(peer(code[local], timing[local], table, fenced))
        exits.append(outside(f"_ZN11direct_exit5carryILi{factor}"))
    assert base[0] == base[1] and trial[0] == trial[1] and exits[0] == exits[1]
    candidate, retry, detour = trial[0]
    ports = [outside(f"_ZN16folded_transform6detail7columnsILb{i}") for i in (0, 1)]

    def interval(step):
        return tuple(1583*step[i] + 45056*(1584*mid[i]+sum(p[i] for p in ports)) + exits[0][i]
                     for i in range(3))

    old, new = interval(base[0]), interval(candidate)
    assert old[0] == 230_414_886_974
    print("Pipeline and interval baseline", base[0], old)
    print("Pipeline and interval peer", candidate, new)
    print("Interval percent decrease", *(round(100*(a-b)/a, 6) for a, b in zip(old, new, strict=True)))
    print("Extra warp probe, reconvergence detour", retry, detour)
    room = [Fraction(a-b, c*6193) for a, b, c in zip(base[0], candidate, retry, strict=True)]
    print("Break-even extra passes per polling warp", *(round(float(v), 6) for v in room))
    return candidate, retry


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable native checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("plain", type=Path)
    parser.add_argument("fenced", type=Path)
    args = parser.parse_args()
    plain, p_cost = compare(args.plain, False)
    fenced, f_cost = compare(args.fenced, True)
    print("Fenced minus acquire per pipeline", *(b-a for a, b in zip(plain, fenced, strict=True)))
    for n in (0, 5, 10, 20, 25, 30):
        delta = tuple(fenced[i]-plain[i] + 6193*n*(f_cost[i]-p_cost[i]) for i in range(3))
        print("Extra polls and fence deltas", n, *delta)
