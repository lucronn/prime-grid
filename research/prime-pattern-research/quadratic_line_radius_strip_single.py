"""One cyclic coefficient per question on a signed strip or a digit rectangle."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import isqrt, prod
from random import Random

from quadratic_line_radius_bilateral import positive_parity

SLOTS = 1 << 23
LOW = (1-F(1, 2**27))*F(87, 100)/SLOTS-F(1, 2**100)
HIGH = F(867, 10**9)
DEBIT = F(4, 10000)+F(1, 2**22)+F(1, 2**100)
MARGIN = F(2, 10**6)
FIVE = (4, 2, 2, 1, 1)


def shape(width, copies, grid):
    area = width//copies
    height = 1 << ((area.bit_length()-1)//2) if grid else 1
    return area//height, height


def odd_floor(x, width, copies, grid):
    m, l = shape(width, copies, grid)
    mean = m*l*x
    if grid:
        remaining = 1-(m+l-2)*MARGIN-(m-1)*(l-1)*x
    else:
        remaining = 1-(m*l-1)*x
    if remaining <= 0 or (copies > 1 and mean >= 1):
        return F(0)
    return remaining*(1-(1-2*mean)**copies)/2


def row_bounds(x, layout, grid):
    return [odd_floor(x, SLOTS >> j, copies, grid)
            for j, copies in enumerate(layout, 1)]


def guarantee(bounds):
    return 1-prod(1-h for h in bounds)-DEBIT


def certify(layout, grid):
    # Every row floor has interval minimum at an endpoint. Bisect until
    # the low-density endpoint itself is a certified global minimum.
    start = row_bounds(LOW, layout, grid)
    target = guarantee(start)
    brackets = [(LOW, HIGH, start, row_bounds(HIGH, layout, grid))]
    checked = 0
    while brackets:
        left, right, a, b = brackets.pop()
        checked += 1
        lower = guarantee(min(u, v) for u, v in zip(a, b))
        if lower >= target:
            continue
        middle = (left+right)/2
        c = row_bounds(middle, layout, grid)
        assert guarantee(c) >= target and checked < 3000
        brackets.extend([(left, middle, a, c), (middle, right, c, b)])
    return target, checked


def cap(bits):
    v = bits//2-330
    assert 2*v-bits+52 < -600
    return F("7.696031554")/(F(".31161166")*(v-20)*F(".693147"))+F(1, 2**600)


def probability_checks():
    for bits in (41146378, 41146380):
        assert cap(bits) < F("0.000001732")
        print("Axis", bits, float(cap(bits)))
    for grid, layout in [(False, (2,)+(1,)*6), (True, (2,)+(1,)*7),
                         (True, (2, 2)+(1,)*5), (True, FIVE)]:
        floor, brackets = certify(layout, grid)
        assert floor > F(1, 2)
        slots = sum(SLOTS >> j for j in range(1, len(layout)+1))
        draws = sum(layout)+len(layout)
        available = []
        k = 83048208
        sq = .0066899224
        for double in (0, .001, sq):
            remaining = (365-75)*86400-.001*slots-2*((4*k-1)*sq+2*k*double)
            available.append((round(remaining/23, 3), round(remaining/(SLOTS-1), 4),
                              round(remaining/slots, 4)))
        print("Grid, copies, floor, intervals, slots, bytes, seconds/reply/visit/slot",
              grid, layout, float(floor), brackets, slots, draws*10286611, available)
    for grid, layout in [(False, (1,)*23), (False, (2,)+(1,)*5),
                         (True, (2,)+(1,)*6)]:
        before = guarantee(row_bounds(LOW, layout, grid))+DEBIT
        print("Control at low", grid, layout, float(before), float(before-DEBIT))
        assert before-DEBIT < F(1, 2)

    q = 9642049
    assert all(q % d for d in range(2, isqrt(q)+1))
    p = F(q-1, q*q)
    assert LOW < p < HIGH
    terms = []
    for j in range(1, 24):
        n = SLOTS >> j
        terms.append(n*p-n*(n-1)*p*p+(n*(n-2)*p/(q*q) if n > 1 else 0))
    print("Conic before debit", float(guarantee(terms)+DEBIT))


def verify_pairs():
    # Rows of a four-column table are consecutive four-bit chunks.
    frequencies = Counter()
    for a, b, c, d in product(range(4), (1, 3), range(3), range(3)):
        sites = tuple((a+b*i) % 4+4*((c+d*j) % 3)
                      for j in range(2) for i in range(2))
        frequencies[sites] += 1
    draws = sum(frequencies.values())
    assert draws == 72
    axis = Counter()
    for (p, q, r, s), count in frequencies.items():
        assert p//4 == q//4 and r//4 == s//4
        assert p % 4 == r % 4 and q % 4 == s % 4
        axis[p, s] += count
    assert len(axis) == 72 and set(axis.values()) == {1}
    failures = 0
    for mask in range(4096):
        columns = [((mask >> i) & 0x111).bit_count() for i in range(4)]
        rows = [((mask >> (4*i)) & 15).bit_count() for i in range(3)]
        p = F(mask.bit_count(), 12)
        u = max(F(max(columns), 3), F(max(rows), 4))
        pairs = odds = 0
        for sites, count in frequencies.items():
            k = sum((mask >> i) & 1 for i in sites)
            pairs += k*(k-1)*count
            odds += (k % 2)*count
        assert pairs <= draws*4*p*(p+2*u)
        assert odds >= draws*4*p-pairs
        failures += pairs > draws*12*p*p
    assert failures
    print("Tables, false independent-pair ceilings", 4096, failures)


def tap(start, step, i, j, R, H):
    a, c = start
    b, d = step
    return (a+b*i) % R+R*((c+d*j) % H)


def points(starts, step, m, l, R, H):
    return [tap(start, step, i, j, R, H)
            for start in starts for j in range(l) for i in range(m)]


def coefficient(tape, starts, step, m, l, R, H):
    # Multiply the translate polynomial by binary factors in the product ring.
    support = set()
    for a, c in starts:
        support.symmetric_difference_update({((-a) % R, (-c) % H)})
    for b, d, length in ((step[0], 0, m), (0, step[1], l)):
        while length > 1:
            shifted = {((u-b) % R, (v-d) % H) for u, v in support}
            support ^= shifted
            b, d, length = 2*b, 2*d, length//2
    return sum(tape[(-u) % R+R*((-v) % H)] for u, v in support) % 2


def descend(tape, starts, step, m, l, R, H, counts):
    a, b = step
    while True:
        if len(starts) > 1:
            left = starts[:len(starts)//2]
            right = starts[len(starts)//2:]
        elif l > 1:
            l //= 2
            left = starts
            right = [(u, (v+l*b) % H) for u, v in starts]
        elif m > 1:
            m //= 2
            left = starts
            right = [((u+m*a) % R, v) for u, v in starts]
        else:
            hit = starts[0][0]+R*starts[0][1]
            assert tape[hit]
            return hit
        bit = coefficient(tape, left, step, m, l, R, H)
        assert bit == sum(tape[i] for i in points(left, step, m, l, R, H)) % 2
        counts["children"] += 1
        starts = left if bit else right


def small_searches():
    counts = Counter()
    rng = Random(231504)
    for a, q, R0, H0 in [(9, 37, 8, 5), (11, 53, 8, 7), (13, 101, 16, 7)]:
        X = 2**a
        for grid, R, H in [(False, q, 1), (True, R0, H0)]:
            Q = R*H
            ys = [2*j+1-Q if grid else (2*j+1+Q) % (2*Q)-Q for j in range(Q)]
            labels = [(X-1)**2-X*y*y for y in ys]
            tape = [positive_parity(v) if v > 0 else 0 for v in labels]
            layout = FIVE if grid else (2, 1, 1, 1, 1)
            for stage, copies in enumerate(layout):
                m, l = shape(16 >> stage, copies, grid)
                for trial in range(32):
                    starts = [(rng.randrange(R), rng.randrange(H)) for _ in range(copies)]
                    step = (rng.randrange(1, R, 2) if grid else rng.randrange(R),
                            rng.randrange(H))
                    if trial == 0:
                        step = (1 if grid else 0, 0)
                        starts = [starts[0]]*copies
                    sites = points(starts, step, m, l, R, H)
                    bit = coefficient(tape, starts, step, m, l, R, H)
                    assert bit == sum(tape[i] for i in sites) % 2
                    counts["rows"] += 1
                    counts["repeats"] += len(sites) != len(set(sites))
                    counts["reflections"] += len({abs(ys[i]) for i in sites}) < len(set(sites))
                    counts["cancellations"] += not bit and any(tape[i] for i in sites)
                    if grid:
                        wrong = sum(tape[(u+step[0]*i+R*(v+step[1]*j)) % Q]
                                    for u, v in starts for j in range(l) for i in range(m)) % 2
                        counts["bad carry"] += bit != wrong
                    if bit:
                        hit = descend(tape, starts, step, m, l, R, H, counts)
                        assert hit in sites
                        counts["recovered"] += 1
                starts = [(i*m, 0) for i in range(copies)]
                step = (1, 1)
                for hit in points(starts, step, m, l, R, H):
                    singleton = bytearray(Q)
                    singleton[hit] = 1
                    assert descend(singleton, starts, step, m, l, R, H, counts) == hit
                    counts["singletons"] += 1
    assert counts["bad carry"] and counts["reflections"] and counts["cancellations"]
    print("Toy coefficient paths", dict(counts))


def rank_at(addresses, cut):
    rows = {}
    for value in addresses:
        high, low = divmod(value, 1 << cut)
        rows.setdefault(high, set()).symmetric_difference_update({low})
    pivots = {}
    for row in rows.values():
        while row:
            key = min(row)
            if key not in pivots:
                pivots[key] = row
                break
            row ^= pivots[key]
    return len(pivots)


def address_checks():
    rng = Random(231504)
    R, H = 2**62, 2**61-1
    Q = R*H
    X = 2**247
    for j, copies in enumerate(FIVE):
        m, l = shape(4096 >> j, copies, True)
        starts = [(rng.randrange(R), rng.randrange(H)) for _ in range(copies)]
        step = (rng.randrange(1, R, 2), rng.randrange(H))
        sites = points(starts, step, m, l, R, H)
        addresses = [((2*i+1-Q)**2-1)//8 for i in sites]
        assert max(addresses) < X//8
        ranks = [rank_at(addresses, cut) for cut in (61, 122, 186)]
        assert ranks[0] <= copies*m and ranks[1] == len(sites) and ranks[2] <= 2*copies*l
        print("Width, low/center/high ranks", len(sites), ranks)


if __name__ == "__main__":
    probability_checks()
    verify_pairs()
    small_searches()
    address_checks()
