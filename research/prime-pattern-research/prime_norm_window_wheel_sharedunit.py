"""Small finite controls and symbolic costs for the full affine wheel."""

from collections import Counter
from decimal import Decimal as D
from itertools import combinations, product
from math import ceil, gcd

import prime_norm_window_wheel_highfilter as high


V = 110_730_941
N = 110_730_916
K = 2*V-high.prefix.M_BITS
P_LO = 48_397_931
P_HI = 48_402_919
RANDOM_UNIT = P_HI+128
RANDOM_SEED = N-P_LO+18+128
LOW, FREE, DEBIT = high.inputs(True)
FIXED = 6*high.GAIN_HI/((N-P_HI-1)*high.line.LN2)
BASE = high.BASE+D(2)**-110


def shift(unit, prime, start, stride, scale):
    inv = pow(72*scale, -1, prime)
    return (unit-17-72*start)*inv % prime, (-72*stride*inv) % prime


def gate(a, d, i, crop, prime, periods, initial, delta):
    raw = (a+i*d)//crop
    return (initial+delta*i+prime*raw) % (prime*periods)


def samples():
    cases = 0
    for prime, periods, crop, ranks in ((5, 16, 4, 8), (7, 22, 2, 4)):
        scale, start = 256, 37
        stride = 2*prime*periods*scale+scale
        size = crop*periods
        assert periods % (3*prime) == 1
        assert all(crop % gcd(gap, size) == 0 for gap in range(1, ranks))
        raw = list(product(range(size), repeat=2))
        initial, delta = shift(2, prime, start, stride, scale)
        rows = [[gate(a, d, i, crop, prime, periods, initial, delta)
                 for i in range(ranks)] for a, d in raw]
        for i, j in combinations(range(ranks), 2):
            pairs = Counter((row[i], row[j]) for row in rows)
            assert len(pairs) == periods**2 and set(pairs.values()) == {crop**2}
            cases += 1
        for i in range(ranks):
            observed = set()
            for unit in range(1, prime):
                base, slope = shift(unit, prime, start, stride, scale)
                for q in range(periods):
                    t = gate(q*crop, 0, i, crop, prime, periods, base, slope)
                    assert (17+72*(start+i*stride+scale*t)) % prime == unit
                    observed.add(t)
            assert len(observed) == (prime-1)*periods
        independent = set(product(range(1, prime), repeat=2))
        shared = {(u, u) for u in range(1, prime)}
        assert len(independent) == (prime-1)*len(shared)
        print("unit", prime, "shared vs independent residues", len(shared), len(independent))
    for periods, crop, gap in ((16, 1, 2), (3, 4, 3)):
        seeds = range(periods*crop)
        pairs = Counter((a//crop, ((a+gap*d)//crop) % periods)
                        for a, d in product(seeds, repeat=2))
        assert len(pairs) < periods**2 or set(pairs.values()) != {crop**2}
        print("failed control", periods, crop, gap, len(pairs), periods**2,
              sorted(set(pairs.values())))
    print("conditional pair laws", cases)


def witnesses():
    prime, periods, crop, ranks, r2 = 5, 16, 4, 8, 4
    stride = 2*prime*periods*r2+4
    stats = Counter()
    for a, d, unit in product((0, 3, 63), (0, 7, 63), (1, 3)):
        base, delta = shift(unit, prime, 37, stride*64, 256)
        observed = Counter()
        targets = set()
        for i in range(ranks):
            t = gate(a, d, i, crop, prime, periods, base, delta)
            target = i*stride+r2*t
            targets.add(target)
            for z in range(-ranks, periods):
                word = base+delta*i+prime*z
                if not 0 <= word < prime*periods:
                    continue
                for wrap in range(ranks+1):
                    residual = a+i*d-crop*(z+periods*wrap)
                    if 0 <= residual < crop:
                        observed[i*stride+r2*word] += 1
                        stats["wrap"] += wrap > 0
                        stats["negative"] += z < 0
                        stats["last crop"] += residual == crop-1
                        stats["wrong sign"] += not 0 <= residual+2*crop*periods*wrap < crop
        assert observed == Counter(targets) and len(observed) == ranks
        for e in range(-1, ranks*stride+1):
            assert observed[e] == (e in targets)
            stats["residuals"] += 1
    assert all(stats[name] for name in ("negative", "last crop", "wrong sign"))
    print("integer witnesses", dict(stats))


def costs(g, h, classes):
    room, old, powers = high.line.schedule(g, h)
    tape = (high.prefix.S+g*(K+2*RANDOM_SEED+classes*RANDOM_UNIT)+7)//8
    room += D(old-tape)*(D(1)/10**9+D(1)/high.line.TRANSPORT)
    room -= 9400*(1+g*classes)
    return room, tape, powers


def pair_controls():
    cases = 0
    for groups in (1, 2, 4):
        for rates in product((1, 3, 5), repeat=6):
            # The two unit choices have offsets ±1. Marginal cap 5, fixed cap 6.
            paired = sum(rates[i]*rates[j]+int((i-j) % groups == 0)
                         for i, j in combinations(range(6), 2))
            bound = (5*5+(ceil(6/groups)-1))*sum(rates)
            assert 2*paired <= bound
            cases += 1
    print("nonuniform score checks", cases)


def net(g, h, classes):
    peers = (h-1)//classes
    loss = ((h-1)*FREE+peers*(FIXED-FREE))/2
    credit = h*LOW*(1-loss)
    return min(D(2)/3, 1-(1-credit)**g)-BASE-g*h*DEBIT


def physical():
    assert K == 1919 and N+K+high.prefix.S == high.line.W
    assert 2*P_HI+2-N == -13_925_076
    assert high.line.N*FIXED < D(".76")
    assert 512*18 < 2**14
    print("prime rate, BT averaged and fixed, debit", *(f"{v:.14g}" for v in (LOW, FREE, FIXED, DEBIT)))
    for p in (62_327_716, N-1856, N):
        b = (p-136)//10
        print("bits b logU gap next", p, b, V-b, p-10*b, p-10*(b+1))
    print("seed, unit", RANDOM_SEED, RANDOM_UNIT)
    for classes in (1, 2, 4, 8, 16):
        valid = []
        for g in range(1, 513):
            lo, hi = 0, high.line.N
            if net(g, hi, classes) < D(".5"):
                continue
            while lo+1 < hi:
                mid = (lo+hi)//2
                if net(g, mid, classes) < D(".5"):
                    lo = mid
                else:
                    hi = mid
            before = net(g, lo, classes)
            after = net(g, hi, classes)
            assert before < D(".5") <= after
            room, tape, powers = costs(g, hi, classes)
            if room > 0:
                valid.append((room/(g*hi), g, hi, room, tape, before, after))
        print("groups", classes, "13 max", f"{net(13,high.line.N,classes):.13f}",
              "13 reference", f"{net(13,483584,classes):.13f}")
        for name, cell, reference in (("first", valid[0], D("3.171900808")),
                                     ("best", max(valid), D("3.635667"))):
            price, g, h, room, tape, before, after = cell
            save = room-reference*g*h
            print(name, g, h, g*h, tape, f"{price:.10f}", f"{room:.7f}",
                  f"{before:.13f}", f"{after:.13f}", "vs ref",
                  f"{100*save/high.line.YEAR:.6f}", f"{high.line.YEAR/(high.line.YEAR-save):.8f}")


if __name__ == "__main__":
    samples()
    witnesses()
    pair_controls()
    physical()

