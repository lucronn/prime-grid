"""Group angular cells by squared norm and read a binary prime locator."""
from math import gcd, isqrt, prod
from random import Random
from time import process_time

from flint import arb, ctx, fmpz

from grid_affine_depth import D_BITS, FACTORS, SHRINK
from grid_affine_root_mass import DIVISOR_BITS
from grid_affine_two_buckets import sieve_constants
from grid_affine_weighted import BITS, LEAVES, N, RISK, TWO, WHEEL
from grid_circle_farey import directions


DEGREE = 21
MASK = (1 << DEGREE)-1
POLYNOMIAL = (1 << DEGREE)+5
SCREEN = 1 << 22
ORDER_BITS = 55_365_469
SIEVE_BITS = 55_365_400


def multiply(a, b):
    value = 0
    while b:
        if b & 1:
            value ^= a
        b >>= 1
        a <<= 1
        if a > MASK:
            a ^= POLYNOMIAL
    return value


def power(a, exponent):
    result = 1
    while exponent:
        if exponent & 1:
            result = multiply(result, a)
        exponent >>= 1
        a = multiply(a, a)
    return result


def tag(group):
    assert 1 <= group <= MASK
    return group | (power(group, 3) << DEGREE)


def decode(word):
    """Recover the nonzero group numbers via the odd-degree half trace."""
    first, third = word & MASK, word >> DEGREE
    if not first:
        return set()
    a = 1 ^ multiply(third, power(first, MASK-3))
    b, term = 0, a
    for _ in range((DEGREE+1)//2):
        b ^= term
        term = power(term, 4)
    if multiply(b, b) ^ b != a:
        return set()
    x = multiply(first, b)
    return {x, first ^ x} - {0}


def codec_checks():
    assert MASK == 7**2*127*337 and all(fmpz(p).is_prime() for p in (7, 127, 337))
    assert power(2, MASK) == 1
    assert all(power(2, MASK//p) != 1 for p in (7, 127, 337))
    rng = Random(2310)
    for _ in range(512):
        a, b = rng.sample(range(1, MASK+1), 2)
        assert decode(tag(a)) == {a} and decode(tag(a) ^ tag(b)) == {a, b}
    assert decode(tag(1) ^ tag(1)) == set()
    assert decode(tag(1) ^ tag(MASK)) == {1, MASK}


def probabilities():
    density = prod(arb(p)/(p-1) for p in FACTORS)
    rate = density/(N*TWO.log())
    height = N+2
    assert LEAVES/(TWO**(BITS-1)-1) < TWO**-492
    low, high, gap = sieve_constants()
    assert gap < arb("1.01064")
    length_bits = N-BITS*LEAVES-WHEEL.bit_length()
    epsilon = TWO**-115
    shift_ratio = (1+epsilon)*height/((1-epsilon)*(N-DIVISOR_BITS))
    assert shift_ratio < arb("1.3")
    tail = TWO**(-DIVISOR_BITS//2)+TWO**(height//2-length_bits)
    assert tail < TWO**-1000
    print("Lines, length, max proofs, prime singleton event, false marks, overflow, net")
    for rows, bits, group in ((1120, 15, 4), (320, 17, 5), (384, 17, 6)):
        width = 1 << bits
        assert width < SCREEN and length_bits-bits-SHRINK.bit_length() > D_BITS
        mu = rate*width
        low_mean, high_mean = mu*(1-TWO**-26), mu*(1+TWO**-58)
        assert arb("3.5")*arb("1.13930")*(1+TWO**-58)+width**2*TWO**-2047/mu**2 < 4
        single = low_mean-4*mu**2
        empty = 1-high_mean
        assert 0 < single < 1 and 0 < empty < 1
        hit = rows*single*empty**(rows-2)*(empty+(rows-1)*single/2)
        false = rows*(arb("1.3")*high_mean/SCREEN+width*tail)
        # Each line starts a new group, costing at most one spare group.
        variance = high/width+gap*high**2-low**2+TWO**-990
        excess = arb((MASK-rows)*group)/(width*rows)-high-TWO**-1000
        assert excess > 0 and 0 < variance < arb("0.00051")
        overflow = (-rows*excess**2/(2*(variance+excess/3))).exp()
        lower = hit-false-overflow-RISK-(2*group)*LEAVES*TWO**(1-BITS)
        assert lower > arb("0.5358")
        print(rows, width, group*2, hit.str(12), false.str(8), overflow.str(8),
              lower.str(13))


def angular_bounds():
    """All counts below are divided by h^2 except the relative setup length z/h."""
    assert 6*ORDER_BITS == N+4 and 3*4 < 16
    log_h = ORDER_BITS*TWO.log()
    z_over_h = TWO**(SIEVE_BITS-ORDER_BITS)
    denominator = (SIEVE_BITS*TWO.log()/2).sqrt()
    assert denominator > 4380
    norm_count = 2/denominator+z_over_h**2
    reciprocal = 2*TWO.sqrt()/denominator+3*z_over_h
    projections = norm_count+reciprocal/2
    assert 6*norm_count*365 < 1 and projections < arb("0.000780")
    lower = (arb("0.5")-1/(1680*log_h))/(2*log_h)
    assert lower > TWO**-28 and 2*ORDER_BITS-28 == 110_730_910
    # Extra direction visits when the projection is a nonunit modulo D.
    h = TWO**ORDER_BITS
    y = 2*h*h
    k_min = TWO**(N-BITS*LEAVES-WHEEL.bit_length())
    log_y = y.log()
    extra = ((4+2/h)*(arb(1)/SCREEN+(1+log_y)/k_min)
             +(6+2*log_h)/h*(1+log_y+y/k_min))
    assert extra < arb("0.000001")
    print("Interval upper / h², projection upper / h², interval savings,",
          "expected fallback visits / h² per input")
    print(norm_count.str(12), projections.str(12), (1/(6*norm_count)).str(10),
          extra.str(8))


def indexed_cells(order, group):
    """Map the common scale D and a direction's slope residue to its angular cell."""
    table = {}
    for cell in directions(order):
        v, d = cell[:2]
        scale = d*d+v*v
        slope = -v*pow(d, -1, scale) % scale
        if not group:
            yield scale, {slope: cell}
            continue
        rows = table.setdefault(scale, {})
        assert slope not in rows
        rows[slope] = cell
    yield from table.items()


def inside(cell, projection, cross):
    v, d, left, den_left, right, den_right = cell
    # Division by the common positive scale cancels in all comparisons.
    u = d*projection-v*cross
    t = v*projection+d*cross
    return 0 < t < u and left*u <= den_left*t and den_right*t < right*u


def read(lines, order, group_size, grouped=True):
    """Accumulate the two field sums across all lines without per-label counters."""
    labels = []
    offset = 0
    for line in lines:
        for index, n in enumerate(line):
            assert n % 12 == 5
            group = offset+1+index//group_size
            labels.append((n, n//(order+1)**2, tag(group)))
        offset += (len(line)+group_size-1)//group_size
    word = intervals = projections = nonunits = contacts = 0
    for scale, cells in indexed_cells(order, grouped):
        intervals += len(labels)
        for n, loss, weight in labels:
            norm = n*scale
            first = isqrt(norm-loss-1)+1
            last = isqrt(norm)
            projections += last-first+1
            for m in range(first, last+1):
                square = norm-m*m
                j = isqrt(square)
                if j*j != square:
                    continue
                if gcd(m, scale) == 1:
                    inverse = pow(m, -1, scale)
                    for cross in (j, -j) if j else (0,):
                        cell = cells.get(cross*inverse % scale)
                        if cell and inside(cell, m, cross):
                            word ^= weight
                            contacts += 1
                elif gcd(n, scale) > 1:
                    for cross in (j, -j) if j else (0,):
                        nonunits += len(cells)
                        for slope, cell in cells.items():
                            if (slope*m-cross) % scale == 0 and inside(cell, m, cross):
                                word ^= weight
                                contacts += 1
    return word, intervals, projections, nonunits, contacts


def direct(n):
    return sum(isqrt(n-t*t)**2 == n-t*t for t in range(1, isqrt(n//2)+1))


def reduced():
    rng = Random(127)
    lines = []
    marked = []
    word = offset = total = primes = composites = 0
    for _ in range(32):
        start = 257+768*rng.randrange(70_000, 100_000)
        step = 768*rng.randrange(1, 500)
        line = [start+i*step for i in range(16)]
        lines.append(line)
        groups = []
        for i, n in enumerate(line):
            points = direct(n)
            assert read([[n]], 24, 4)[-1] == points
            total += points
            prime = bool(fmpz(n).is_prime())
            assert not prime or points == 1
            primes += prime
            if points & 1:
                word ^= tag(offset+1+i//4)
                composites += not prime
                groups.append(1+i//4)
        marked.append(groups)
        offset += 4
    print("Independent 512-label grid, contacts, primes, extra marks, word",
          total, primes, composites, word)
    for order in (8, 24, 32):
        shared = read(lines, order, 4)
        assert shared[0] == word and shared[-1] == total and shared[-2] > 0
        print("Grouped order, word, intervals, projections, fallback checks, contacts",
              order, *shared)
    for n in (5, 17, 29, 41, 53, 65, 77, 125, 245, 605):
        assert read([[n]], 19, 4)[-1] == direct(n)
    singles = [(line, groups[0]) for line, groups in zip(lines, marked) if len(groups) == 1]
    assert len(singles) >= 2
    for line, group in singles:
        assert decode(read([line], 24, 4)[0]) == {group}
        alternate = read([line, line], 24, 4)[0]
        assert decode(alternate) == {group, 4+group}
    print("Singleton and repeated-line decoder checks", 2*len(singles))


def compare():
    # Large strides and widely separated lines avoid a thin-annulus assumption.
    lines = [[257+768*(2**27+1234567*i+100123*j) for i in range(8)] for j in range(16)]
    results = []
    for grouped in (False, True):
        started = process_time()
        counts = read(lines, 128, 4, grouped)
        seconds = process_time()-started
        results.append(counts)
        print("Grouped, word, intervals, projections, fallback checks, contacts, CPU s",
              grouped, *counts, round(seconds, 4))
    before, after = results
    assert before[0] == after[0] and before[-1] == after[-1]
    assert after[1] < before[1] and after[2] < before[2]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.prec = 192
    ctx.threads = 1
    codec_checks()
    probabilities()
    angular_bounds()
    reduced()
    compare()
