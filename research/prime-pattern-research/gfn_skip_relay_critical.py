"""Compare alternating column ownership with separate signal handoffs."""

from dataclasses import dataclass
from functools import cache

from gfn_floor_placement import ROLES, assignments


MIDDLE = 66_891_776
LAST = 127


@dataclass(frozen=True)
class Work:
    inverse: list
    forward: list
    carry: list
    # Inverse work that must follow the preceding carry in a merged turn.
    publish: list
    start: tuple
    bootstrap: int
    common: int
    held_tail: int
    first_skip: int = 0
    final_before: int = 0
    final_after: int = 0
    # Signal-only splits at the reuse wait, first shared store and release.
    before_wait: tuple = ()
    before_store: tuple = ()
    read: tuple = ()


def prices(stress="fixed", arm="signal"):
    """Use the successful-poll sm_75 visits of the selected build."""
    def factor(role, t):
        if stress == role:
            return 1.25
        if stress == "parity" and role == ("I" if t % 2 == 0 else "F"):
            return 1.25
        if stress == "burst" and role == ("I" if t % 8 < 4 else "F"):
            return 1.5
        return 1

    inverse = [factor("I", t) for t in range(LAST)]
    forward = [factor("F", t) for t in range(LAST+1)]
    extra = 15 if arm == "signal" else 22
    carry = [574*16]+[577*16+extra]*126+[571*16]
    groups = []
    for g in range(32):
        # Four delays of equal size per group keep the total work uniform.
        groups.append([cost*factor("C", t)+(9247/4 if stress == "rotate" and g == t % 32 else 0)
                       for t, cost in enumerate(carry)])
    if arm != "signal":
        assert arm in ("separate", "merged")
        merged = arm == "merged"
        # PC 1190 starts every turn. Cut separate at the reconvergence
        # after publication (1805 separate or 1824 merged).
        inv = (610 if merged else 606)*16+10
        fwd = 583*16 if merged else 594*16+9
        skip = (4 if merged else 10)*16
        back = (2 if merged else 5)*16
        suffix = 10*16+9+10 if merged else 0
        return Work(
            [(inv+(9 if merged and t else 0))*f for t, f in enumerate(inverse)],
            [(fwd-(back if t >= 126 else 0))*f for t, f in enumerate(forward)],
            groups,
            [suffix*f for f in inverse],
            (800, 800+inv+skip), 867, 16*11, skip,
            first_skip=skip,
            final_before=(7 if merged else 9)*16,
            final_after=10*16+9 if merged else 0,
        )
    return Work(
        [(601*16+5*(t >= 3)-16*(t == 126))*f for t, f in enumerate(inverse)],
        [(573*16+9-16*(t == LAST))*f for t, f in enumerate(forward)],
        groups,
        [(7-(t == 126))*16*f for t, f in enumerate(inverse)],
        (560, 10176), 913, 16*10, 15*16,
        before_wait=tuple((2660-2382)*16*f for f in inverse),
        before_store=tuple((2594-2382)*16*f for f in inverse),
        read=tuple(((2096-1769-6)*16-9*15)*f for f in forward),
    )


def fixed_roles(work, drain=0):
    """One independent server per block. Each piece shares the same column prices."""
    inverse, forward = work.start
    # Held flag precedes 15 forward setup sites on each warp.
    groups = [forward-work.held_tail+work.bootstrap]*32
    released = []
    for t in range(LAST+1):
        if t < LAST:
            prefix = work.before_wait[t]
            available = released[t-3] if t >= 3 else 0
            inverse = max(inverse+prefix, available)+work.inverse[t]-prefix
        for g in range(32):
            groups[g] = max(groups[g], inverse)+work.carry[g][t]
        start = max(forward, max(groups))
        released.append(start+work.read[t])
        forward = start+work.forward[t]+drain
    return forward


def alternating(work, *, merged=False, drain=0, wait="entry"):
    """At turn t, bank t mod 2 finishes I(t) then F(t-1)."""
    columns = list(work.start)
    groups = [columns[1]-work.held_tail+work.bootstrap]*32
    hidden = {"entry": (0,)*LAST, "stores": work.before_store, "transpose": work.before_wait}[wait]
    # Tile -1 was the held inverse. Turns 127 and 128 are forward-only.
    for t in range(LAST+2):
        bank = t % 2
        previous = max(groups)
        if t < LAST:
            if t >= 3 and drain:
                # A late barrier can hide residual store latency, not visits.
                columns[bank] += max(0, drain-hidden[t])
            columns[bank] += work.inverse[t]
            if t and merged:
                columns[bank] = max(columns[bank], previous+work.publish[t])
            ready = columns[bank]
        else:
            columns[bank] = max(columns[bank]+drain+work.final_before, previous)+work.final_after
            ready = 0
        if t:
            columns[bank] = max(columns[bank], previous)+work.forward[t-1]
        else:
            columns[bank] += work.first_skip
        if t <= LAST:
            for g in range(32):
                groups[g] = max(groups[g], ready)+work.carry[g][t]
    return max(columns)+drain


@cache
def supports():
    result = {tuple(pair for pair, n in zip(ROLES, row, strict=True) if n)
              for row in assignments()}
    assert len(result) == 352
    return tuple(sorted(result))


def assigned(work, alternate):
    """Cumulative issue demand per physical block, independent of when it waits."""
    first, second = work.start
    first += work.first_skip+work.final_before+work.final_after
    second += work.final_before+work.final_after
    for t, value in enumerate(work.inverse):
        if alternate and t % 2:
            second += value
        else:
            first += value
    for t, value in enumerate(work.forward):
        if alternate and t % 2:
            first += value
        else:
            second += value
    carry, = {sum(row)+work.bootstrap for row in work.carry}
    return dict(I=first+work.common, F=second+work.common, C=carry+work.common)


def peaks(assigned_work):
    pairs = {p: sum(assigned_work[r] for r in p) for p in ROLES}
    return [MIDDLE+40*max(pairs[p] for p in roles) for roles in supports()]


def saving(old, new):
    return 100*(old-new)/old


def placements(work, trial):
    base = peaks(assigned(work, False))
    relay = peaks(assigned(trial, True))
    changes = [saving(a, b) for a, b in zip(base, relay, strict=True)]
    return min(changes), max(changes), sum(x > 0 for x in changes), sum(x < 0 for x in changes)


def audit():
    work = prices()
    old = assigned(work, False)
    new = assigned(work, True)
    for costs in (old, new):
        assert MIDDLE+22*(costs["I"]+costs["F"])+32*costs["C"] == 157_761_960
    print("Signal and relay matched A/B/C loads", old, new)
    print("Stress, signal, separate, merged, percent saved, pair-load range, wins and losses")
    stresses = ("fixed", "I", "F", "C", "burst", "parity", "rotate")
    for stress in stresses:
        trial = prices(stress)
        base = fixed_roles(trial)
        relay = alternating(trial)
        merged = alternating(trial, merged=True)
        assert merged >= relay
        low, high, wins, losses = placements(trial, trial)
        print(stress, base, relay, merged, *(round(x, 6) for x in
              (saving(base, relay), saving(base, merged), low, high)), wins, losses)
    assert fixed_roles(work) == sum(work.inverse)+work.start[0]+sum(work.forward[-2:])+9247
    assert alternating(work) == 1_222_300
    assert alternating(work, merged=True) == 1_222_508
    for drain in (0, 400, 2000, 4000):
        early = alternating(work, drain=drain, wait="stores")
        owned = alternating(work, drain=drain, wait="transpose")
        late = alternating(work, drain=drain)
        assert owned <= early <= late
        print("Residual delay, signal, relay waiting before I, stores or transpose",
              drain, fixed_roles(work, drain), late, early, owned)
    removed = 22*124
    first = removed*(5+3*16)
    retained = 4096*20+2816*14
    retries = removed*9
    assert removed+4096+2816 == 9640 and retained+retries == 145896
    print("Removed handoffs, selected first visits, extra poll saving", removed, first, retries)
    for repeat in (0, 1, 10, 25):
        total = 157_761_960+repeat*(retained+retries)
        print("Retries, isolated visit saving %", repeat, round(100*(first+repeat*retries)/total, 7))
    print("Actual relay prices, path, percent saved, pair-load range, wins and losses")
    for arm in ("separate", "merged"):
        merged = arm == "merged"
        for stress in stresses:
            baseline = prices(stress)
            trial = prices(stress, arm)
            path = alternating(trial, merged=merged)
            low, high, wins, losses = placements(baseline, trial)
            print(arm, stress, path, round(saving(fixed_roles(baseline), path), 6),
                  round(low, 6), round(high, 6), wins, losses)
            if stress == "fixed":
                loads = assigned(trial, True)
                assert loads["I"] == loads["F"] and losses == 352
                total = MIDDLE+44*loads["I"]+32*loads["C"]
                assert total == (158_685_152 if merged else 158_997_024)
                assert path == (1_242_722 if merged else 1_249_212)
                print("Loads, aggregate and omitted-poll break-even", loads, total,
                      (total-157_761_960)/retries)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable cost and schedule checks")
    audit()
