"""Test the common necessary condition for all active finer directions."""

from collections import Counter, defaultdict
from itertools import product

from prime_norm_half_jump import first, second
from prime_norm_half_rays import inverse_ray, shifts, split_slope


def direction_keys(k, extra, stats):
    a = k-2-extra
    step = 2**a
    limit = 2**(2*k-5)
    width, height = 2**(k-2), 2**(k-3)
    base = step-1
    graph = {second(s) % step: s for s in range(step)}
    ratios = []
    for r in range(step):
        s = graph[(base-first(r)) % step]
        ratios.append((4*r+1)*pow(48*s+9, -1, 4*step) % (4*step))
    assert set(ratios) == set(range(1, 4*step, 4))
    exceptional = set()
    u, v = width//step, height//step
    for dr, ds in product(range(1-u, u), range(1-v, v)):
        if dr == ds == 0:
            continue
        classes = {i for i, slope in enumerate(ratios) if (slope*dr+ds) % (2*step) == 0}
        if classes:
            assert dr and ds and (dr & -dr) == (ds & -ds)
            assert len(classes) <= 2*(dr & -dr)
            exceptional.update(classes)
    assert len(exceptional) <= 4*u*v
    stats["exceptional"] += len(exceptional)
    stats["regular"] += step-len(exceptional)
    modulus = 2*step**2
    population = defaultdict(list)
    points = []
    for r in range(-width//2, width//2):
        for s in range(-height//2, height//2):
            value = first(r)+second(s)
            if value % step != base:
                continue
            population[r % step, value % modulus].append((r, s))
            if value < limit:
                points.append((value, r, s))
    for target, r, s in points:
        possible = population[r % step, target % modulus]
        if len(possible) > 1:
            assert r % step in exceptional
            stats["same possible"] += 1
        for odd in (0, 1):
            m = 2*k-2+odd
            q = 2**m
            root = split_slope(m, k, r, s)
            assert root % (4*step) == ratios[r % step]
            for h in range(k+1, k+extra+1):
                for slope in range(root, 2**h, 2**k):
                    assert inverse_ray(m, h, target, r, s, slope) == 1
                    stats["true directions"] += 1
                    inv = pow(12*slope*slope+1, -1, q)
                    for (key, residue), candidates in population.items():
                        for x, y in candidates:
                            e = 4*x+1-slope*(48*y+9)
                            if e % (4 << (m-h)):
                                continue
                            intercept = first(x)+second(y)-(e*e//8)*inv
                            for offset, half in product(shifts(m, q), (0, q//2)):
                                other = (intercept-offset+half) % q
                                if other >= limit or other % step != base:
                                    continue
                                assert inverse_ray(m, h, other, x, y, slope) == (1 if half == 0 else -1)
                                assert key == r % step and other % modulus == residue
                                if other != target:
                                    stats["other slot"] += 1
                                elif (x, y) != (r, s):
                                    assert key in exceptional
                                    stats["same slot"] += 1


def draws():
    stats = Counter()
    for period, gap, offset in product((8, 16, 32), (1, 2, 3, 4), (0, 5)):
        # Reindex the first target at index 2. The extra 2J anchor values
        # cover every shifted interval, including its short boundary.
        start, length = 8*period, period
        original_pairs = Counter()
        clipped_pairs = set()
        for a, b in product(range(start), range(length)):
            pair = ((a+2*b) % period, (a+2*b+gap*(offset+b)) % period)
            original_pairs[pair] += 1
            if a+2*b >= start:
                clipped_pairs.add(pair)
        for left, right in product(range(period), repeat=2):
            original = original_pairs[left, right]
            copies = (start+2*length)//period
            enlarged = copies*sum((left+gap*(offset+b)-right) % period == 0 for b in range(length))
            assert original <= enlarged
            assert enlarged == copies*(gap & -gap)*int((right-left) % (gap & -gap) == 0)
            stats["enlargements"] += 1
            stats["strict"] += original < enlarged
            stats["cut"] += (left, right) in clipped_pairs
    print("same row", dict(stats))


def physical():
    k, extra = 166096420, 55000000
    a = k-2-extra
    assert a == 111096418
    assert a < 117521795 and 2*a+1-117521795 < k+368
    assert 2*a+1 > k+21
    assert 2*k-3*a-6 == -1096420
    assert 2*k-3*a-3+24 == -1096393
    assert 2*k-3*a-6+46+2 == -1096372
    assert 320*10**9*8*365.25*86400 < 2**67
    print("minimum coordinate and norm bits", a, 2*a+1)


if __name__ == "__main__":
    physical()
    totals = Counter()
    for bits, depth in [(7, 1), (7, 2), (8, 1), (8, 2), (9, 2), (9, 3)]:
        direction_keys(bits, depth, totals)
    print("direction overlaps", dict(totals))
    draws()
