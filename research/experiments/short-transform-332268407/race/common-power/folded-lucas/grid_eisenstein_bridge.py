"""Exact equal-size raw-projection identities on the fixed 75-million grid."""
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import gcd, isqrt, lcm, prod
from time import process_time

import numpy as np

from grid_eisenstein_angles import coordinates, parameters
from grid_eisenstein_validate import SOURCE, WITNESS_DIGEST

CORE = 56
OUTER = 24
COUNT = 1 + 2*OUTER + 3*CORE
SCALE = 1_000_000
H = 7*13*19*31
MODULUS = H*37


def mass(point):
    a, _, d = point
    return Fraction(a*a, d)


def total(points):
    return sum(map(mass, points), Fraction())


def reduced_example():
    """Two pairs on one smaller wheel with different certified prime counts."""
    pairs = (((43, 17, 679), (67, 31, 1843)), ((29, 25, 679), (85, 7, 1843)))
    assert total(pairs[0]) == total(pairs[1])
    A = lcm(679, 1843, 29, 43, 67, 85)
    J = 7*19*97
    q = 199
    K = A*A*q
    U = 3**103
    assert U > 4*K*K+1
    Z = U*K
    T = Z*(Z+1)
    E = A*A*T//3
    products = []
    results = []
    for points in pairs:
        labels = [1+T*a*a//d for a, _, d in points]
        L = prod(labels)
        X = pow(2, E, L)
        G = gcd(L, X*X+X+1)
        products.append(L)
        results.append(G)
        for n, (a, b, d) in zip(labels, points):
            assert a*a+3*b*b == 4*d
            if a != 43:
                assert pow(2, n-1, n) != 1
                continue
            # Pocklington certificate, using the same base for every factor.
            F = Z*a*a//d
            assert F*F > n and (n-1) % F == 0 and pow(2, n-1, n) == 1
            for p in (3, 5, 7, 17, 19, 29, 43, 67, 97, 199):
                assert F % p == 0 and all(p % j for j in range(2, isqrt(p)+1))
                assert gcd(pow(2, (n-1)//p, n)-1, n) == 1
                while F % p == 0:
                    F //= p
            assert F == 1 and n.bit_length() == 489 and G == n
    assert results[1] == 1
    assert products[0]-products[1] == 295_783_488*(T//J)**2
    assert [v % q**2 for v in products] == [26_269, 26_269]
    assert [v % q**2 for v in results] == [12_140, 1]
    print("Two-pair control, raw product and selected residues", 26_269, 12_140, 1)


def residue(value, p):
    """Reduce p times a remaining rational mass modulo p."""
    scaled = p*value
    return scaled.numerator*pow(scaled.denominator, -1, p) % p


def table(primes, x, y, i, j):
    a, b = zip(*(coordinates(x, y, i, j, s, u) for s in (-1, 1) for u in (-1, 1)))
    return np.hstack(a), np.hstack(b), np.tile(primes[i]*primes[j], 4)


def clean(keys, a, b):
    packed = (a << 32) | b
    index = keys.searchsorted(packed)
    return packed != keys[np.minimum(index, len(keys)-1)]


def core_table(primes, x, y, keys):
    i, j = np.triu_indices(CORE, 1)
    a, b, d = table(primes, x, y, i, j)
    live = clean(keys, a, b)
    groups = [[] for _ in range(CORE)]
    excluded = []
    points = zip(a.tolist(), b.tolist(), d.tolist())
    for point, ok, high in zip(points, live, np.tile(j, 4)):
        if ok:
            groups[high].append(point)
        else:
            excluded.append(point)
    left = sorted(excluded, key=lambda t: (t[2], t[0]))[:COUNT]
    assert len(left) == len(set(left)) == COUNT
    error = abs(total(left)-2*COUNT)
    assert error+6 <= 4+(CORE-5)
    print("Core composites, chosen, absolute deviation from twice the count",
          len(excluded), len(left), float(error))
    return groups, left


def rotate(bits, shift, p, mask):
    moved = bits << shift
    return (moved & mask) | (moved >> p)


def pair_steps(p, points):
    """The even choices give an initial residue. Each swap adds a difference."""
    weights = [a*a*pow(d//p, -1, p) % p for a, _, d in points]
    changes = [(v-u) % p for u, v in zip(weights[::2], weights[1::2])]
    return sum(weights[::2]) % p, changes


def outer_coverage(primes, x, y, keys):
    """Two disjoint lists per outside prime, each covering every residue."""
    i = np.arange(CORE)[None, :]
    j = np.arange(CORE, len(primes))[:, None]
    a, b, d = table(primes, x, y, i, j)
    live = clean(keys, a, b)
    count = live.sum(axis=1)
    assert count.min() >= 4*OUTER
    scaled = a*a*SCALE//d
    order = np.argsort(np.where(live, scaled, 5*SCALE), kind="stable")
    rows = np.arange(len(j))[:, None]
    offsets = 2*np.arange(OUTER)
    last = 2*(count[:, None]//2-OUTER)
    pools = []
    for parity in (0, 1):
        cols = np.hstack((offsets+0*rows, last+offsets))+parity
        chosen = order[rows, cols]
        assert live[rows, chosen].all()
        weights = scaled[rows, chosen]
        low = weights[:, ::2].sum(axis=1)-2*OUTER*SCALE
        high = weights[:, 1::2].sum(axis=1)-2*OUTER*SCALE+OUTER
        assert low.min() >= -2*SCALE and high.max() <= 2*SCALE
        pool = np.stack([v[rows, chosen] for v in (a, b, d)], axis=-1)
        pools.append(pool)
        for p, choices in zip(primes[CORE:].tolist(), pool):
            _, changes = pair_steps(p, choices.tolist())
            mask = (1 << p)-1
            reach = 1
            for change in changes:
                reach |= rotate(reach, change, p, mask)
                if reach == mask:
                    break
            assert reach == mask
        print("Outside list, primes, lower and upper deviation bounds",
              parity, len(pool), int(low.min())/SCALE, int(high.max())/SCALE)
    return pools


def choose_outer(p, target, choices):
    offset, changes = pair_steps(p, choices)
    needed = (target-offset) % p
    mask = (1 << p)-1
    history = [1]
    for delta in changes:
        history.append(history[-1] | rotate(history[-1], delta, p, mask))
    answer = []
    for j in reversed(range(OUTER)):
        swap = not (history[j] >> needed & 1)
        answer.append(choices[2*j+swap])
        if swap:
            needed = (needed-changes[j]) % p
    assert needed == 0
    return answer


def triples(p, group):
    """Record witnesses for every sign and residue even after one deletion."""
    weights = [a*a*pow(d//p, -1, p) % p for a, _, d in group]
    errors = [a*a*SCALE//d-2*SCALE for a, _, d in group]
    common = [-1]*(2*p)
    witnesses = [[] for _ in common]
    missing = 2*p
    for i, j, k in combinations(range(len(group)), 3):
        low = errors[i]+errors[j]+errors[k]
        if SCALE <= low <= 4*SCALE-3:
            sign = 0
        elif -4*SCALE <= low <= -SCALE-3:
            sign = 1
        else:
            continue
        key = sign*p + (weights[i]+weights[j]+weights[k]) % p
        if common[key] == 0:
            continue
        overlap = common[key] & ((1 << i) | (1 << j) | (1 << k))
        if overlap != common[key]:
            common[key] = overlap
            witnesses[key].append((group[i], group[j], group[k]))
            if overlap == 0:
                missing -= 1
                if missing == 0:
                    break
    assert missing == 0
    return witnesses


def reduced_weight(point, modulus):
    a, _, d = point
    assert modulus % d == 0
    value = (modulus//d)*a*a
    assert value % 6 == 1
    return value//6


def reach_base(points, save=False):
    """Bit j in row k records a k-element subset of scaled weight j."""
    rows = [1]+[0]*11
    history = []
    for point in points:
        shift = reduced_weight(point, H)
        if save:
            history.append(rows.copy())
        for k in range(11, 0, -1):
            rows[k] |= rows[k-1] << shift
    return rows[11], history


def base_coverage(base, step):
    """Cover the whole final interval for each possible forbidden coordinate."""
    common = None
    for bad in base:
        bits, _ = reach_base([t for t in base if t != bad])
        common = bits if common is None else common & bits
    shifts = [[] for _ in range(37)]
    weights = [reduced_weight(t, MODULUS) for t in step]
    for group in combinations(range(len(step)), 4):
        offset = sum(weights[j] for j in group)+(37-1)*11//6
        shifts[offset % 37].append((offset//37, group))
    covered = 0
    for r, candidates in enumerate(shifts):
        low = -((15+6*r-26*MODULUS)//(6*37))
        high = (34*MODULUS-15-6*r)//(6*37)
        mask = (1 << (high+1)) - (1 << low)
        missing = [mask]*len(step)
        for delta, group in candidates:
            complement = ~(common << delta)
            for j in range(len(step)):
                if j not in group:
                    missing[j] &= complement
            if not any(missing):
                break
        assert not any(missing)
        covered += high-low+1
    assert covered == 2_644_218
    print("Base positions, 37 positions, final exact targets", len(base), len(step), covered)
    return common, shifts


def finish(forced, remaining, base, step, coverage):
    common, shifts = coverage
    value = remaining*MODULUS
    assert value.denominator == 1 and 26*MODULUS <= value <= 34*MODULUS
    assert (int(value)-15) % 6 == 0
    quotient, r = divmod((int(value)-15)//6, 37)
    for delta, group in shifts[r]:
        take = [step[j] for j in group]
        goal = quotient-delta
        if forced not in take and goal >= 0 and (common >> goal) & 1:
            break
    else:
        raise AssertionError("Missing 37-step completion")
    allowed = [point for point in base if point != forced]
    bits, history = reach_base(allowed, save=True)
    assert bits >> goal & 1
    count = 11
    for point, rows in zip(reversed(allowed), reversed(history)):
        if not (rows[count] >> goal & 1):
            take.append(point)
            goal -= reduced_weight(point, H)
            count -= 1
    assert goal == count == 0
    return take


def represent(forced, primes, left, groups, outer, choices, base, coverage):
    """Construct a surviving right side containing the requested coordinate."""
    outside = primes[CORE:].tolist()
    pivots = [p for p in outside if forced[2] % p == 0]
    pivots += [p for p in outside[:2] if p not in pivots][:2-len(pivots)]
    assert len(pivots) == 2
    right = [forced]
    remaining = total(left)-mass(forced)
    for p in pivots:
        index = outside.index(p)
        for pool in outer:
            options = list(map(tuple, pool[index].tolist()))
            if forced not in options:
                break
        assert forced not in options
        correction = choose_outer(p, residue(remaining, p), options)
        right.extend(correction)
        remaining -= total(correction)
    for i in reversed(range(5, CORE)):
        p = int(primes[i])
        error = remaining-2*(COUNT-len(right))
        # The i-4 pending pivots can each remove at least one unit of error.
        assert abs(error) <= i
        key = residue(remaining, p) + (p if error < 0 else 0)
        pick = next(triple for triple in choices[i][key] if forced not in triple)
        right.extend(pick)
        remaining -= total(pick)
    right.extend(finish(forced, remaining, base, groups[4], coverage))
    assert len(right) == len(set(right)) == COUNT and forced in right
    assert set(left).isdisjoint(right) and total(left) == total(right)
    return right


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    start = process_time()
    reduced_example()
    records = np.memmap(SOURCE, mode="r", dtype="<u4").reshape(-1, 3)
    assert sha256(records).hexdigest() == WITNESS_DIGEST
    keys = np.unique((records[:, 0].astype(np.int64) << 32) | records[:, 1])
    assert len(keys) == 780_641
    _, primes, x, y, _ = parameters()
    assert primes[:5].tolist() == [7, 13, 19, 31, 37]
    groups, left = core_table(primes, x, y, keys)
    outer = outer_coverage(primes, x, y, keys)
    choices = {i: triples(int(primes[i]), groups[i]) for i in range(5, CORE)}
    print("Triple pivots, signed residue classes", len(choices), 2*sum(map(int,primes[5:CORE])))
    base = sum(groups[:4], [])
    coverage = base_coverage(base, groups[4])
    print("Fixed composite batch digest", digest(left))
    split = set(map(int, primes))
    for forced in examples(primes, x, y, groups, outer):
        right = represent(forced, primes, left, groups, outer, choices, base, coverage)
        for a, b, d in right:
            assert (a & b & 1) and a*a+3*b*b == 4*d
        a, b, _ = np.array(right).T
        assert clean(keys, a, b).all()
        assert prod(p for p in split if forced[2] % p == 0) == forced[2]
        print("Forced point, right digest", forced, digest(right))
    print("CPU seconds", process_time()-start)


def digest(points):
    return sha256(np.array(sorted(points), dtype="<u4")).hexdigest()


def examples(primes, x, y, groups, outer):
    yield (1, 11, 91)
    yield groups[4][0]
    yield groups[CORE-1][0]
    yield tuple(outer[0][-1, 0].tolist())
    for sign in (-1, 1):
        for unit in (-1, 1):
            a, b = coordinates(x, y, -1, -2, sign, unit)
            yield int(a), int(b), int(primes[-1]*primes[-2])


if __name__ == "__main__":
    main()
