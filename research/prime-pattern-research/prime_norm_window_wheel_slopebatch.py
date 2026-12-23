"""Price the common-slope law, preserving dependence between its panels."""

from collections import Counter
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import product

from prime_norm_window_wheel_sameband import K, SEED, base


RANK_LIMIT = 524287
TOTAL_LIMIT = 2**23-1
TARGET = D(".5")
MARGIN = D("1e-18")
LOSS = base.BASE+D(2)**-22-D(2)**-32+D(2)**-110


def union(probability, count):
    return 1-(1-probability)**count


def chord(mean, rho, panels):
    lower = int(rho)+1
    fraction = rho-(lower-1)
    return ((1-fraction)*union(mean/lower, panels)
            +fraction*union(mean/(lower+1), panels))


def laws():
    stats = Counter()
    for period in (5, 7):
        for ranks in range(2, period+1):
            for mask in range(1, 1 << period):
                masks = [mask]
                if mask % 3 == 0:
                    masks.append(mask//3)
                cap = F(max(m.bit_count() for m in masks), period)
                mean = ranks*F(sum(m.bit_count() for m in masks), period*len(masks))
                rho = (ranks-1)*cap
                states = []
                for slope in range(period):
                    counts = Counter()
                    for pattern, a in product(masks, range(period)):
                        matches = sum((pattern >> ((a+i*slope) % period)) & 1
                                      for i in range(ranks))
                        counts[matches] += 1
                    size = counts.total()
                    assert sum(j*n for j, n in counts.items()) == size*mean
                    safe = F(counts[1]+counts[2], size)
                    live = 1-F(counts[0], size)
                    resume = F(counts[0]+counts[3], size)
                    states.append((safe, live, resume))
                for panels in range(1, 5):
                    exact = sum(union(live, panels) for _, live, _ in states)/period
                    naive = union(sum(row[1] for row in states)/period, panels)
                    old = sum(safe*sum(resume**j for j in range(panels))
                              for safe, _, resume in states)/period
                    coarse = max(0, 1-rho/2)*union(min(mean, F(1)), panels)
                    limited = min(mean, F(2, panels+1))
                    improved = chord(limited, rho, panels)
                    assert coarse <= old <= exact and improved <= exact <= naive
                    stats["unsafe iid"] += naive > exact
                    stats["strict"] += improved > coarse and limited == mean
                    stats["mixture"] += len(masks) > 1
                    stats["laws"] += 1
    assert stats["unsafe iid"] and stats["strict"] and stats["mixture"]
    assert len({(a, (a+2*d) % 6) for a, d in product(range(6), repeat=2)}) == 18
    print("conditional panel checks", dict(stats))


def bitsets():
    events = (0, 1, 5, 5, 7, 8, 15, 16, 16, 16, 18, 18)
    bits = bytearray(3)
    for index in events:
        bits[index//8] ^= 1 << (index % 8)
    selected = {i for i in range(19) if bits[i//8] & (1 << (i % 8))}
    assert selected == {i for i in events if events.count(i) % 2}
    assert len(selected) >= 4 and selected != set(events)
    print("parity ranks", sorted(selected))


def interval_upper(groups, panels, array, lo, hi):
    """Upper bound on the net guarantee as H varies in [lo,hi]."""
    shared = panels//groups
    mean = hi*base.LOW
    rho = (lo-1)*base.FIXED
    if array:
        assert (shared+1)*mean <= 2
        score = chord(mean, rho, shared)
    else:
        assert groups == 1
        score = (1-rho/2)*union(mean, shared)
    return union(score, groups)-LOSS-panels*lo*base.DEBIT


def first(groups, panels, array, limit):
    # The rank penalty may overtake the mean. Search left first, pruning by
    # the upper endpoint of the mean and lower endpoints of both penalties.
    top = min(limit, TOTAL_LIMIT//panels)
    stack = [(1, top)]
    while stack:
        lo, hi = stack.pop()
        bound = interval_upper(groups, panels, array, lo, hi)
        if bound < TARGET-MARGIN:
            continue
        if lo == hi:
            assert bound > TARGET+MARGIN
            before = interval_upper(groups, panels, array, lo-1, lo-1)
            assert before < TARGET-MARGIN
            return lo, before, bound
        mid = (lo+hi)//2
        stack.extend(((mid+1, hi), (lo, mid)))
    return None


def price(groups, panels, ranks, array):
    room, old, proof = base.costs(panels, ranks, 1)
    tape = (base.high.prefix.S+groups*SEED+panels*(K+SEED+base.RANDOM_UNIT)+7)//8
    room += D(old-tape)*(D(1)/10**9+D(1)/base.high.line.TRANSPORT)
    storage = 0
    if array:
        storage = panels*((ranks+7)//8)
        room -= D(panels*ranks)/10**6+D(storage)/base.high.line.TRANSPORT
    return room, tape, storage, proof


def scan(array, limit, slopes):
    valid = []
    for panels in range(1, 97):
        groups = slopes or panels
        if panels % groups:
            continue
        crossing = first(groups, panels, array, limit)
        if not crossing:
            continue
        ranks, before, after = crossing
        room, tape, storage, proof = price(groups, panels, ranks, array)
        positions = panels*ranks
        assert room > 0 and positions < 2**23
        valid.append((positions, room/positions, panels, ranks, tape, storage,
                      before, after, room))
    assert valid
    print("array", array, "limit", limit, "slopes", slopes or "independent")
    for label, result in (("first", valid[0]), ("fewest", min(valid)),
                          ("best", max(valid, key=lambda row: row[1]))):
        positions, seconds, panels, ranks, tape, storage, before, after, room = result
        print(label, panels, ranks, positions, f"{before:.13f}", f"{after:.13f}",
              "tape, storage", tape, storage, "room", f"{room:.6f}", f"{seconds:.10f}")
    return valid[0]


def physical():
    print("rate, cap, debit", *(f"{v:.15g}" for v in (base.LOW, base.FIXED, base.DEBIT)))
    room, _, _, proof = price(16, 16, 488726, False)
    print("proof", f"{proof:.6f}", "reference", f"{room:.6f}")
    assert base.FIXED*RANK_LIMIT < 1 and base.LOW*(1 << 22) < 1
    assert 96*95//2 < 2**13 and 96*3 < 2**9
    scan(False, RANK_LIMIT, 1)
    for limit in (RANK_LIMIT, 2**22):
        for groups in (1, 2, 4, 8, None):
            scan(True, limit, groups)


if __name__ == "__main__":
    laws()
    bitsets()
    with localcontext() as ctx:
        ctx.prec = 48
        physical()
