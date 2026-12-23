"""Priority debit in the signed strip, with exhaustive small-window checks."""

from fractions import Fraction as F
from itertools import combinations
from math import comb


N = 65_536
W = 1 << 23
EPS = F(1, 1 << 100)
EDGE = F(1, 1 << 45)
SLOT = F(".0004")/W + EDGE
P = (1 - F(1, 1 << 27))*F(".87")/W - EPS
CUT = F(1, 1 << 22)
CAP = F("8.67e-7")


def debits():
    # Bounds imported from the one-slope sieve and the reduced-square proof.
    level = 41_146_000
    k, wheel_bits = 83_048_208, 755_450
    y_floor = k - wheel_bits
    assert y_floor - (2**23 + 23) > 200
    assert y_floor - 29 > 2*level + 50 + 600
    assert 1 + level*F(".7") < 2**25
    sieve = F("7.696031554")/(F(".31161166")*(level-20)*F(".693147"))
    assert sieve + F(1, 1 << 600) < CAP
    assert (F(1, 1 << 27) + EPS)*CAP < F(1, 1 << 47) < EDGE
    assert y_floor - 2 - 256 > 82_292_495
    assert 2*k + 1 - 2*(256+100) > 36_000_000
    # Recheck the interval-dependent exponents of the previous square tail.
    v_floor = y_floor - 2 - 256
    m_upper = y_floor + 1 + 9_000_000
    corr = k - 16_000_000 + 29
    phase = (m_upper + max(corr, m_upper-30_000_000) + 3)//2
    assert m_upper + 27 - 80_000_000 < phase
    assert phase + 28 + 2*18_000 + 28 < v_floor - 410
    assert 32_000_000 + 2*wheel_bits + 30_000_000 < v_floor - 300
    assert m_upper < 2*(k + wheel_bits - 1 - 4_000_000)
    bound = 1 << 25
    b = F(".00003714")*bound/(bound-1) + F(1, (1 << 20)-1)
    small = F(".00000124")*(1 + EPS)*b/(1-b)
    content = F(1, 1 << 110) + F(1, 1 << 256)
    larger = 2*(F(20, 19 << 95) + F(1, 1 << 272) + F(1, 1 << 400))
    assert W*small < F(".000396260714")
    assert W*content < F("6.47e-27") and W*larger < F("4.46e-22")
    assert W*(small+content+larger) < F(".0004")
    print("sieve, edge prime, composite per W", float(sieve), float(CAP/(1 << 27)),
          float(W*(small+content+larger)))


def noncancellation(m):
    return 1 - F(m-1, (1 << 32)-1)


def bonferroni(m, x):
    t = m*N
    return t*x - comb(t, 2)*x*x


def oversized(m, x):
    return m*comb(N, 2)*x*x/3


def large_density(m):
    t = m*N
    occupied = t*CUT/(1+(t-1)*CUT)
    return noncancellation(m)*(occupied-oversized(m, CAP))


def compare(left, right):
    # Hold the fallback probability fixed over the entire interval.
    c = noncancellation(left)
    h = noncancellation(right)*bonferroni(right, P)
    assert h < F(1, 2) and right*N*CUT <= 1 and large_density(right) >= h
    price = (left+right)*N*SLOT + EPS
    square, k = F(66_899_224, 10**10), 83_048_208
    proof = (4*k-1)*square
    spare = 290*86400 - F((left+right)*N, 1000) - 2*proof
    print("seconds per answer", (spare - 4*k*square)//7, spare//7)
    first = large_density(left)
    high = first + (1-first-oversized(left, CAP))*h - price
    print("rows, slots, fallback, large-x floor", left, right, (left+right)*N,
          float(h), float(high))
    for version in ("unshifted", "diameter", "sum"):
        scores = []
        for x in (P, CUT):
            if version == "unshifted":
                loss = h*oversized(left, x)
            else:
                scale = 2 if version == "diameter" else 3
                loss = x*x/3*(2*h*comb(N, 2) + (left-1)*N*N*h*h/(scale*c))
            scores.append(h + (1-h)*c*bonferroni(left, x) - loss - price)
        assert scores[0] <= min(scores[1], high)
        print(version, *(f"{float(s):.12f}" for s in scores))
        if version == "sum":
            assert scores[0] > F(1, 2)
    return scores[0]


def shorter_schedules():
    # Optimistic value of this bound, ignoring all debits and root loss.
    rates = [bonferroni(m, P) for m in range(65)]
    assert all(a < b for a, b in zip(rates, rates[1:]))
    optimistic = max((1 - (1-rates[l])*(1-rates[104-l]), l) for l in range(41, 65))
    assert optimistic[0] < F(1, 2) and optimistic[1] == 52
    print("104 optimistic", float(optimistic[0]))


def right_spine(rows, capacity):
    assert rows < capacity and capacity.bit_count() == 1
    blocks = []
    start = 0
    while capacity > 1:
        capacity //= 2
        blocks.append(max(0, min(rows-start, capacity)))
        start += capacity
    assert sum(blocks) == rows
    return blocks


def fixed_schedule(left, right):
    blocks = right_spine(right, 64)
    price = (left+right)*N*SLOT + EPS
    block_pairs = sum(comb(b*N, 2) for b in blocks)

    def repeats(m, x):
        return comb(m, 2)*(N-1)*x*x

    def first(x):
        t = left*N
        return (4*t*x-t*(t-1)*x*x)/6 - repeats(left, x) - oversized(left, x)

    def fallback(x):
        t = right*N
        occupied = t*x/(1+(t-1)*x)
        return occupied - repeats(right, x) - oversized(right, x) - block_pairs*x*x/10

    def high(a, b):
        g = min(first(a), first(b))
        h = min(fallback(a), fallback(b))
        risk = oversized(left, b)
        assert 0 <= g <= 1-risk and 0 <= h <= 1
        return g+(1-g-risk)*h - price

    h = bonferroni(right, P) - repeats(right, P)
    assert h < F(1, 2) and bonferroni(right, CUT) - repeats(right, CUT) >= h

    def low(x):
        debit = (2*h*comb(N, 2) + (left-1)*N*N*h*h/3)*x*x/3
        return h + (1-h)*(bonferroni(left, x)-repeats(left, x)) - debit - price

    print("fixed rows, blocks", left, right, blocks)
    print("fixed fallback at cut, double cut, cap",
          *(f"{float(fallback(x)):.12f}" for x in (CUT, 2*CUT, CAP)))
    wide = high(CUT, CAP)
    bounds = (low(P), low(CUT), high(CUT, 2*CUT), high(2*CUT, CAP))
    print("fixed high unsplit, low endpoints, split high floors",
          *(f"{float(y):.12f}" for y in (wide, *bounds)))
    assert wide > F(1, 2) and min(bounds) == low(P) > F(1, 2)


def toy_spine(tags):
    blocks = right_spine(3, 4)
    assert blocks == [2, 1]
    gains = successes = 0
    for mask in range(1 << 12):
        labels = [tags[i % 5] for i in range(12) if mask >> i & 1]
        rows = [0, 0, 0]
        for i in range(12):
            if mask >> i & 1:
                rows[i//4] ^= tags[i % 5]
        first, second = rows[0] ^ rows[1], rows[2]
        recovered = -1
        if first:
            recovered = 0 if rows[0] else 1
        elif second:
            recovered = 2
        safe = all(((mask >> j) & 15).bit_count() <= 2 for j in (0, 4, 8))
        distinct = len(set(labels)) == len(labels)
        small = (mask & 255).bit_count() <= 4 and (mask >> 8).bit_count() <= 4
        if safe and distinct and small and mask:
            assert recovered >= 0 and rows[recovered]
        if safe and recovered >= 0:
            successes += 1
            gains += first == second
    assert gains > 0
    print("toy spine, safe recoveries, zero-total gains", 1 << 12, successes, gains)


def mul(a, b):
    # z^4 + z^3 + z^2 + z + 1 over F_2.
    value = 0
    while b:
        if b & 1:
            value ^= a
        b >>= 1
        a <<= 1
        if a & 16:
            a ^= 31
    return value


def toy(m, n):
    table = [[mul(a, b) for b in range(16)] for a in range(16)]
    assert all(len(set(row)) == 16 for row in table[1:])
    tags = [1]
    for _ in range(4):
        tags.append(table[2][tags[-1]])
    assert table[2][tags[-1]] == 1 and len(set(tags)) == 5
    if m == 3:
        toy_spine(tags)
    bitmask = (1 << n)-1
    words = [0]*(1 << n)
    for mask in range(1, 1 << n):
        words[mask] = words[mask & (mask-1)] ^ tags[(mask & -mask).bit_length()-1]
    small = [words[i] for i in range(1 << n) if i.bit_count() <= 2]
    assert len(small) == len(set(small))

    t = m*n
    deficits, boundary = [], []
    # Rewards are in units of 1/30. H=1/2 and c=(16-m)/15.
    for window in range(1 << t):
        rows = [(window >> (v*n)) & bitmask for v in range(m)]
        roots = 0
        for beta in range(1, 16):
            result = 0
            for row in reversed(rows):
                result = table[beta][result] ^ words[row]
            roots += result == 0
        if any(words[row] for row in rows):
            assert roots <= m-1
        unsafe = any(row.bit_count() >= 3 for row in rows)
        reward = roots if unsafe else 30-roots
        k = window.bit_count()
        deficits.append(15 + (16-m)*(k-comb(k, 2)) - reward)
        boundary.append(15*(comb(rows[0].bit_count(), 2) + comb(rows[-1].bit_count(), 2)))

    interior = []
    for mask in range(1 << (t-n)):
        points = [i for i in range(t-n) if mask >> i & 1]
        interior.append(sum(max(0, 15*n-3*(16-m)*(j-i)) for i, j in combinations(points, 2)))
    miss_edge = miss_middle = 0
    sequences = 1 << (t+n-1)
    for flags in range(sequences):
        core = (flags >> n) & (len(interior)-1)
        count = core.bit_count()
        bill = interior[core] if count == 3 else 0
        total = ends = 0
        for s in range(n):
            window = (flags >> s) & ((1 << t)-1)
            total += 3*deficits[window]
            if count < 3:
                ends += boundary[window]
        assert total <= bill + ends
        miss_edge += total > bill
        miss_middle += total > ends
    print("toy rows, width, sequences, missing edge/interior", m, n, sequences,
          miss_edge, miss_middle)
    return miss_edge, miss_middle


if __name__ == "__main__":
    debits()
    shorter_schedules()
    compare(64, 63)
    assert compare(53, 52) > compare(52, 53)
    fixed_schedule(64, 63)
    fixed_schedule(53, 52)
    failures = [toy(2, 5), toy(3, 4)]
    assert all(sum(column) for column in zip(*failures))
