"""Finite Cartier runs on the fixed Proth interval, including the readout layer."""

from itertools import combinations
from math import comb, gcd
from time import process_time

import numpy as np
from flint import fmpz, nmod_mat, nmod_poly

from proth_binary_interval import COUNT, LIMIT, offset
from proth_interval_archive import survivors
from proth_interval_mirror import DEPTH, P, TAG, U, lucas, seed_mod
from proth_interval_nodes import interval


SCALE = 1 << 46
PLACES = tuple(3**i for i in range(1, 16))
# Coordinates are 1, binom(x,1), binom(x,2), evaluated at one trit.
INDICATORS = ((1, 2, 1), (0, 1, 1), (0, 0, 1))


def tags(y, t, labels):
    """Invert the small tag denominators. Four iterations lift one trit to 16."""
    a = 6*labels + 5
    d = (y+a) % TAG
    inv = np.ones_like(d)
    for _ in range(4):
        inv = inv * (2 - d*inv % TAG) % TAG
    assert np.all(d*inv % TAG == 1)
    word = (-a*t % TAG)*inv % TAG
    assert np.all(word % 3 == 1)
    return np.array([(word//p) % 3 for p in PLACES], dtype=np.int8)


def pair_masses(live, y, t):
    """Rounded reciprocal sums for all 105 unordered pairs of tag trits."""
    pairs = list(combinations(range(15), 2))
    tables = np.zeros((15, 15, 3, 3), dtype=np.int64)
    mass = 0
    for start in range(0, COUNT, 1 << 16):
        labels = start + np.flatnonzero(live[start:start+(1 << 16)])
        digits = tags(y, t, labels)
        weights = SCALE//(6*labels+5) + 1
        mass += int(weights.sum())
        # bincount uses doubles. Positive integer sums below 2^53 are exact.
        assert mass < 3*SCALE < 2**53
        for i, j in pairs:
            cells = 3*digits[i] + digits[j]
            values = np.bincount(cells, weights, minlength=9)
            tables[i, j] += values.astype(np.int64).reshape(3, 3)
    for i, j in pairs:
        assert tables[i, j].sum() == mass
        tables[j, i] = tables[i, j].T
    return tables


def extra(labels):
    """Charge the three largest possible prime corrections in the support."""
    assert len(labels) >= 3
    return sum(SCALE//offset(int(k)) + 1 for k in labels[:3])


def universal(live):
    """Any admissible seed gives the same six-read span on labels modulo 9."""
    masses, populations = [], []
    for residue in range(9):
        labels = residue + 9*np.flatnonzero(live[residue::9])
        populations.append(len(labels))
        masses.append(int((SCALE//(6*labels+5) + 1).sum()))
    assert populations[3] - populations[6] == -256
    small = 2*(masses[3] + masses[6])
    assert small*100_000 < 96_264*SCALE
    upper = extra(range(3))
    assert 1000*(sum(masses) + upper) < 2835*SCALE
    for i in range(3):
        assert 1000*(sum(masses[i::3]) + upper) < 1267*SCALE
    bounds = []
    for first in range(3):
        for a, b in combinations(range(first, 9, 3), 2):
            head = [k for k in range(100) if live[k] and k % 9 in (a, b)]
            bounds.append(masses[a] + masses[b] + extra(head))
    worst = max(bounds)
    assert worst*1000 < 927*SCALE
    print("Class populations", populations)
    print("All-seed order ratios, first trit and six reads", small/SCALE, worst/SCALE)


def combinations_by_cost(live, tables, y, t):
    """Expand [x_i=a](x_j-b) in the decoder columns and bound its raw order."""
    head = np.flatnonzero(live[:1024])
    digits = tags(y, t, head)
    for i, p in enumerate(PLACES):
        for a, coeffs in enumerate(INDICATORS):
            indicator = {k*p: c for k, c in enumerate(coeffs) if c}
            selected = digits[i] == a
            mass = int(tables[i, (i+1) % 15, a].sum())
            yield mass + extra(head[selected]), indicator
            # A triple has its first split before the final tag position.
            if i == 14:
                continue
            for j, q in enumerate(PLACES):
                if i == j:
                    continue
                for b in range(3):
                    partial = mass - int(tables[i, j, a, b])
                    surcharge = extra(head[selected & (digits[j] != b)])
                    row = {k+q: c for k, c in indicator.items()}
                    if b:
                        row.update({k: (-b*c) % 3 for k, c in indicator.items()})
                    yield partial + surcharge, row


def span(live, y, t):
    """Sparse elimination over F_3 in increasing order of certified cost."""
    tables = pair_masses(live, y, t)
    rows = sorted(combinations_by_cost(live, tables, y, t), key=lambda pair: pair[0])
    pivots = {}
    for cost, row in rows:
        if 1000*cost >= 838*SCALE:
            break
        while row:
            p = max(row)
            c = row[p]
            if p not in pivots:
                pivots[p] = {k: (c*v) % 3 for k, v in row.items()}
                largest = cost
                break
            for k, v in pivots[p].items():
                row[k] = (row.get(k, 0) - c*v) % 3
                if not row[k]:
                    del row[k]
    offsets = {0, *PLACES, *(2*p for p in PLACES)}
    offsets.update(p+q for p, q in combinations(PLACES, 2))
    offsets.update(2*p+q for p in PLACES[:-1] for q in PLACES if q != p)
    assert pivots.keys() == offsets and len(offsets) == 332
    print("Tested combinations, rank, largest chosen order ratio",
          len(rows), len(pivots), largest/SCALE)


def state_bounds(y, total):
    """Verify the inequalities without forming B or the product of denominators."""
    assert y.bit_length() == 332_192_842
    assert LIMIT << 332_192_815 < y < (LIMIT << 332_192_816) - LIMIT
    assert y < (366_000_000 << DEPTH)
    assert 12*U > 5*P and 3**18 > 366_000_000
    # Assume d <= bound. The totient estimate then gives fewer than cap indices.
    bound = 1_550_600_000_000_000
    cap = 23_000_000_000
    assert 9*bound**2 < 2*cap**3
    assert 3**100_000 < 2**158_497
    # At most three prime labels are omitted in the transformed case.
    assert 158_497*bound + 100_000*cap < 100_000*(total-4)*332_192_815
    print("Lower bound on independent stripped states", bound + 1)


def order(n):
    value = 1
    for k in range(1, n):
        value = value*3 % n
        if value == 1:
            return k
    raise AssertionError("Order absent")


def shortest_run(values):
    """Minimum homogeneous recurrence length on just this finite list."""
    for r in range(1, len(values)):
        rows = [values[k:k+r+1] for k in range(len(values)-r)]
        left = nmod_mat([row[:-1] for row in rows], 3)
        if left.rank() == nmod_mat(rows, 3).rank():
            return r
    return len(values)


def finite_control():
    """The input Y=80 has n=17 and E=40. Check k=3 through 40 only."""
    for t in (1, 4, 7):
        for top in (1, 8):
            streams = []
            for mult in (1, 1+3**40):
                values = []
                for k in range(3, 41):
                    exp = -mult*t*pow(17, -1, 3**(k+2)) % 3**(k+2)
                    values.append(lucas(exp, top*3**k))
                streams.append(values)
            assert streams[0][-1] != streams[1][-1]
            first = next(k for k, (u, v) in enumerate(zip(*streams), 3) if u != v)
            raw, composed = map(shortest_run, streams)
            assert first >= (40 if top == 1 else 39)
            assert raw + composed > first - 3
            print("T, high index, first difference, orders", t, top, first, raw, composed)


def controls():
    """Check section coefficients against direct inversion and finite LCM degrees."""
    checks = cases = 0
    one = nmod_poly([1], 3)
    z = nmod_poly([0, 1], 3)
    for y, length in [(80, 1), (320, 1), (1280, 1), (7040, 2), (17600, 2)]:
        ns = [1+y//offset(i) for i in range(length)]
        e = y//2
        b = 3**e
        for t in range(1, min(40, min(ns)//2), 3):
            recurrence = one
            divisors = set()
            for n in ns:
                period = order(n//gcd(n, t))
                factor = z**period - one
                recurrence = recurrence * (factor // recurrence.gcd(factor))
                divisors.update(i for i in range(1, period+1) if period % i == 0)
                if not fmpz(n).is_prime():
                    assert 2*period <= n-1
                assert (b % n == n-1) == bool(fmpz(n).is_prime())
                for k in (3, 4, e-2, e-1, e):
                    power = 3**k
                    h = t*pow(power, -1, n) % n
                    for mult in (1, 1+b):
                        alpha = -mult*t*pow(n, -1, power*9) % (power*9)
                        exp = -((mult-1)//power*t+h)*pow(n, -1, 9) % 9
                        assert alpha//power == exp
                        digits = fmpz(alpha).str(3).zfill(k+2)
                        # The index has just two upper trits and three lower ones.
                        compact = int(digits[:2]+digits[-3:], 3)
                        for d in (0, 3, 6, 9, 12, 15):
                            for top in (1, 8):
                                lhs = lucas(compact, top*27+d)
                                rhs = lucas(exp, top)*lucas(alpha % 27, d) % 3
                                assert lhs == rhs
                                checks += 1
            degree = sum(int(fmpz(r).euler_phi()) for r in divisors)
            assert recurrence.degree() == degree
            cases += 1
    for i, coefficients in enumerate(INDICATORS):
        for j in range(3):
            assert sum(c*comb(j,k) for k,c in enumerate(coefficients)) % 3 == (i == j)
    print("Scaled coefficients and LCM checks", checks, cases)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Verification requires assertions")
    started = process_time()
    finite_control()
    controls()
    live = survivors()
    assert live.sum() == 7_398_429 and live[-1]
    universal(live)
    value = interval()[1]
    state_bounds(value, int(live.sum()))
    y, t = int(value % TAG), seed_mod(P, U, TAG)
    del value
    print("Y and T mod 3^16", y, t)
    span(live, y, t)
    print("CPU seconds", round(process_time()-started, 3))
