"""Tiny joint theta sections and a finite target rank certificate."""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import comb, factorial, isqrt
from time import process_time

from flint import fmpz

from cubic_orientation import crt
from quadratic_line_cubes import INDEX_BITS, U
from quadratic_line_fourth import even_lines
from quadratic_line_start import K_BITS
from quadratic_line_stride import pair_count, sample
from quadratic_theta_block import theta
from smooth import row_rank
from structure import primes_through


SLOTS = 2_182_988
POOL = 5_000_000
LIMIT = 2**16


def compressed(limit):
    """(N-209)/72 is a triangle plus 36b²-20b for b of either sign."""
    values = bytearray(limit+1)
    for b in range(-isqrt(limit), isqrt(limit)+1):
        shift = 36*b*b-20*b
        a = 0
        while shift + a*(a+1)//2 <= limit:
            values[shift + a*(a+1)//2] ^= 1
            a += 1
    return values


def small_products():
    raw, nine, projected = [bytearray(LIMIT+1) for _ in range(3)]
    for x in range(1, isqrt(LIMIT)+1, 2):
        for y in range(1, isqrt((LIMIT-x*x)//8)+1, 2):
            n = x*x+8*y*y
            raw[n] ^= 1
            nine[n] ^= x % 3 == 0
            projected[n] ^= x % 3 == 0 and y % 9 in (4, 5)
    assert raw[2::9] == nine[2::9] == projected[2::9]
    assert projected[:209].count(1) == 0
    series = compressed((LIMIT-209)//72)
    assert projected[209::72] == series
    # Independent Euler products from Jacobi's formulas, truncated exactly.
    mask = (1 << len(series))-1
    poly = 1
    for j in range(1, len(series)):
        for exponent in (j, 2*j, 72*j, 72*j-56, 72*j-16):
            if exponent < len(series):
                poly ^= (poly << exponent) & mask
    assert poly == sum(bit << j for j, bit in enumerate(series))
    assert raw != nine and nine != projected
    print("Products, projected hits, differences dropping x then y filters",
          len(raw), sum(projected), sum(a != b for a, b in zip(raw, nine)),
          sum(a != b for a, b in zip(nine, projected)))
    ranks = []
    for bits in range(1, 10):
        width = 1 << bits
        ranks.append(row_rank(sum(value << j for j, value in enumerate(series[i::width]))
                              for i in range(width)))
    print("Truncated section ranks after 1 through 9 bits", ranks)


def wrapped():
    stats = Counter()
    for a, z, first, period in even_lines():
        values = compressed((a*a-209)//72)
        shifts = [2*(z*(first+18*i))**2 for i in range(period)]
        for offset, stride in ((0, 1), (period-1, 3), (period//2, 5)):
            for length in sorted({1, max(1, period//2), period}):
                draw = sample(period, offset, stride, length)
                oracle = triangle = nine = restricted = 0
                for i in draw:
                    n = a*a-shifts[i]
                    j, r = divmod(n-209, 72)
                    assert r == 0
                    triangle ^= values[j] if j >= 0 else 0
                    for x, y in theta(n):
                        if y % 2:
                            oracle ^= 1
                            nine ^= x % 3 == 0
                            restricted ^= x % 3 == 0 and y % 9 in (4, 5)
                    stats["shift terms"] += 1
                assert oracle == triangle == nine == restricted
                stats["queries"] += 1
                stats["odd"] += oracle
        stats["compressed entries"] += len(values)
    print("Wrapped coefficient replay", dict(stats))


def mul(left, right):
    x, y = left
    a, b = right
    return x*a-2*y*b, x*b+y*a


def ideal_points(n):
    """Independent x²+2v² count by Cornacchia and prime-ideal allocations."""
    values = [(1, 0)]
    for p, e in fmpz(n).factor():
        p, e = int(p), int(e)
        if p % 8 in (5, 7):
            if e % 2:
                return set()
            values = [mul(z, (p**(e//2), 0)) for z in values]
            continue
        a, b = p, int(fmpz(-2).sqrtmod(p))
        while b*b > p:
            a, b = b, a % b
        c = isqrt((p-b*b)//2)
        assert b*b+2*c*c == p
        powers = [(1, 0)]
        for _ in range(e):
            powers.append(mul(powers[-1], (b, c)))
        choices = [mul(powers[e-j], (x, -v)) for j, (x, v) in enumerate(powers)]
        values = [mul(z, r) for z in values for r in choices]
    assert all(x*x+2*v*v == n and v % 2 == 0 for x, v in values)
    return {(abs(x), abs(v)//2) for x, v in values if x and v}


def diagonal_controls():
    stats = Counter()
    for w in range(1, 256, 2):
        n = 17*w*w
        points = theta(n)
        assert set(points) == ideal_points(n)
        bit = sum(y % 2 for _, y in points) % 2
        assert (3*w, w) in points
        stats["odd w"] += 1
        stats["mixed y parity"] += any(y % 2 == 0 for _, y in points)
        if w % 17:
            assert bit == 1
            stats["admissible at nine"] += n % 9 == 2
        else:
            stats["failure allowing 17"] += bit == 0
    assert stats["failure allowing 17"] and stats["mixed y parity"]
    print("Diagonal checks", dict(stats))


def miniature():
    """Actual seven-row joint minor with all three shifts active throughout."""
    shifts = [2*(14*(5+18*i))**2 for i in (0, 1, 4)]
    step = 9*64
    residue = (209+shifts[0]) % step  # 209 is 17 mod 64 and 2 mod 9.
    width = 64
    lows = [(r-residue)//step for r in range(residue, step*width, step) if r % 7 == 0][:7]
    assert len(lows) == 7 and len({r % 49 for r in lows}) == 7
    representatives = {}
    for w in range(7, 2_000_000, 14):
        n = shifts[0]+17*w*w
        if n-max(shifts) <= step*width or n % step != residue or w % 17 == 0:
            continue
        if not all((n-d) % 5 == 0 and (n-d) % 25 for d in shifts[1:]):
            continue
        high, low = divmod((n-residue)//step, width)
        if low in lows:
            representatives.setdefault(low, high)
        if len(representatives) == 7:
            break
    assert len(representatives) == 7
    columns = []
    stats = Counter()
    for own in lows:
        high = representatives[own]
        word = 0
        for i, r in enumerate(lows):
            n = residue+step*(high*width+r)
            assert n > max(shifts)
            bit = 0
            for j, d in enumerate(shifts):
                m = n-d
                assert m % 9 == 2
                if own != r:
                    assert m % 7 == 0 and m % 49
                elif j:
                    assert m % 5 == 0 and m % 25
                points = ideal_points(m)
                bit ^= sum(y % 2 for _, y in points) % 2
                stats["active terms"] += 1
                stats["valuation two or more but odd"] += m % 49 == 0 and len(points) % 2
            assert bit == (r == own)
            word |= bit << i
        for r in range(width):
            n = residue+step*(high*width+r)
            if n % 7:
                bit = sum(y % 2 for d in shifts for _, y in ideal_points(n-d)) % 2
                stats["unrestricted low words"] += 1
                stats["unrestricted low failures"] += bit
        columns.append(word)
    assert row_rank(columns) == 7 and stats["valuation two or more but odd"]
    assert stats["unrestricted low failures"]
    print("Joint minor, largest w, controls", columns, w, dict(stats))


def five_choice(slopes, anchor, w):
    return [i for i, d in enumerate(slopes) if i != anchor
            and (17*w*w+2*(slopes[anchor]**2-d*d)) % 25 in (5, 10, 15, 20)]


def assignment_controls():
    stats = Counter()
    for slopes in combinations_with_replacement(range(13), 4):
        zeros = sum(d % 5 == 0 for d in slopes)
        if 0 < zeros < 4:
            best = max(len(five_choice(slopes, anchor, w))
                       for anchor in range(4) for w in range(1, 13) if w % 5)
            assert best >= zeros and 5*best >= 2*(4-zeros)
            stats["modulo 25 profiles"] += 1
    primes = [p for p in primes_through(4096) if p > 101 and p % 8 in (5, 7)]
    slopes = [14*(5+18*i) for i in range(9)]
    for anchor, d in enumerate(slopes):
        w = max(range(1, 13), key=lambda x: len(five_choice(slopes, anchor, x)))
        skip = five_choice(slopes, anchor, w)
        w = crt(w, 25, 2, 17)
        modulus = 25*17
        assigned = []
        for i, other in enumerate(slopes):
            if i == anchor or i in skip:
                continue
            diff = 2*(other*other-d*d)
            if (anchor, i) == (4, 3):
                assert diff == -2*17*168**2
                assert all(pow(17*diff, (p-1)//2, p) != 1 for p in primes)
                for trial in range(19, 1024, 34):
                    cofactor = trial**2+2*168**2
                    assert pow(cofactor, 8, 17) == 16
                    assert sum(y % 2 for _, y in theta(17*cofactor)) % 2 == 0
                    stats["exceptional pair cancellations"] += 1
                continue
            p = next(p for p in primes if modulus % p and pow(17*diff, (p-1)//2, p) == 1)
            root = int(fmpz(diff*pow(17, -1, p)).sqrtmod(p))
            w = crt(w, modulus, root, p)
            modulus *= p
            assigned.append((p, diff))
        bad = set()
        for p, diff in assigned:
            lifts = [j for j in range(p) if (17*(w+j*modulus)**2-diff) % (p*p) == 0]
            assert len(lifts) == 1
            bad.update(lifts)
            stats["assigned primes"] += 1
        accepted = next(j for j in range(len(assigned)+1) if j not in bad)
        w += accepted*modulus
        assert all((17*w*w-diff) % p == 0 and (17*w*w-diff) % (p*p) for p, diff in assigned)
        assert w % 17 == 2 and five_choice(slopes, anchor, w) == skip
        stats["simultaneous lifts"] += 1
    print("Assignment controls", dict(stats))


def prime_counts(bits):
    """Prime counts in each odd class modulo eight on the floor quotients."""
    end = 2**bits
    small = range(1, isqrt(end)+1)
    keys = sorted(set(small).union(end//i for i in small), reverse=True)
    counts = {x: [(x-r)//8+1-int(r == 1) for r in (1, 3, 5, 7)] for x in keys}
    for p in range(3, isqrt(end)+1, 2):
        before = counts[p-1]
        if counts[p] == before:
            continue
        indices = [(p*r % 8)//2 for r in (1, 3, 5, 7)]
        for x in keys:
            if x < p*p:
                break
            source = counts[x//p]
            out = counts[x]
            for i, j in enumerate(indices):
                out[i] -= source[j]-before[j]
    return counts


def census():
    primes = primes_through(4096)[1:]
    small = prime_counts(12)
    for x, counts in small.items():
        assert counts == [sum(p <= x and p % 8 == r for p in primes) for r in (1, 3, 5, 7)]
    table = prime_counts(28)
    available = sum(table[2**28][2:])-sum(table[2**26][2:])
    wheel = table[2**25][3]-table[2**20][3]
    assert available >= POOL and wheel >= 50_000
    print("Small endpoints, inert pool, wheel supply", len(small), available, wheel)


def moment_controls():
    counts = Counter()
    for period in (8, 16, 32):
        for length in range(2, period+1):
            hist = Counter()
            for start, stride in product(range(period), range(1, period, 2)):
                block = sample(period, start, stride, length)
                hist.update((block[i], block[j]) for i in range(length) for j in range(i))
            for (a, b), total in hist.items():
                h = (a-b) & (b-a)
                assert 4*total == 2*h*pair_count(length, h)
                counts["unordered rank pairs"] += 1
    for p in (5, 7, 13, 23, 29, 31):
        good = sum(pow(2*17*(a*a-b*b), (p-1)//2, p) == 1
                   for a, b in product(range(p), repeat=2))
        assert 2*good == (p-1)**2
        counts["local laws"] += 1
    for m in range(1, 13):
        for r in range(1, 7):
            # Exact 2r-th centered moment on independent fair signs.
            actual = sum(comb(m, i)*(2*i-m)**(2*r) for i in range(m+1))
            assert actual <= 2**m*factorial(2*r)*m**r//(2**r*factorial(r))
            counts["moment bounds"] += 1
    print("Sampling controls", dict(counts))


def budget():
    # Every term of the centered moment uses at most 24 distinct odd moduli.
    assert 24*28+24+240 < INDEX_BITS
    # Hoeffding's two-sided integral gives 2*r!*(pool/2)^r.
    deviation = POOL*49//100-1_600_000
    moment = 2*factorial(12)*(POOL//2)**12
    bad = Fraction(moment+1, deviation**24)*SLOTS**2
    assert bad < Fraction(1, 2**100)
    no_mix = Fraction(41, 10*SLOTS)
    assert bad+no_mix < Fraction(19, 10**7)
    # 2/5 of nonmultiples or all multiples of 5 can be removed.
    left = (5*SLOTS+6)//7
    assert left < 1_600_000
    low_bits = 2_000_050
    p_bits = 1_000_025
    assert low_bits >= 2*p_bits
    dyadic = 2*U+4
    modulus_bits = dyadic+low_bits+p_bits+28*left+12
    # Choose n in a subinterval of [A²-(ZR)², A²], leaving room for low swaps.
    window_bits = 2*(U+24_199_213+INDEX_BITS)
    max_root_bits = 2*K_BITS+1
    interval_bits = window_bits-max_root_bits-7
    assert interval_bits-modulus_bits > 1_000_000
    assert dyadic+low_bits+4 < window_bits-4
    assert Fraction(left, 2**26)+Fraction(1, 2**20) < 1
    print("Bad-pair, no-mix ceilings, remaining slots", float(bad), float(no_mix), left)
    print("CRT bit bound, w interval exponent, slack", modulus_bits, interval_bits,
          interval_bits-modulus_bits)


if __name__ == "__main__":
    start = process_time()
    small_products()
    wrapped()
    diagonal_controls()
    miniature()
    assignment_controls()
    moment_controls()
    budget()
    census()
    print("Process seconds beyond imports", process_time()-start)
