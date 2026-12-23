"""Finite one-coordinate prime caps and toy Selberg controls."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import ceil, cos, gcd, pi, prod

from cf_sieve import prime_quotients
from cycle_bit import SQUARE_SECONDS
from probe import HI, LO
from quadratic_single_bounds import B, LIVE, M, N, V_BITS
from quadratic_support import exp_interval
from structure import primes_through


DIGITS = 85_500_000


def reciprocal_bound():
    """Upper sum on factors of any B-rough integer below 2^N."""
    counts, sums = prime_quotients(28)
    end = 2**28
    top = 2**27
    budget = N//25
    assert counts[B] == 2_063_689
    remaining = budget-(counts[top]-counts[B])
    assert remaining > 0
    # At least this many bits are occupied by large primes of the split wheel.
    assert 20*(1_031_727-counts[2**20]) > 18_900_000
    upper = Q(remaining, top)
    for j in range(2, 8):
        a, b = end//(j+1), end//j
        count = counts[b]-counts[a]
        mass = sums[b]-sums[a]
        upper += Q((a+b)*count-mass, a*b)
    print("Factor budget, primes through 2^27 above B, reciprocal bound",
          budget, budget-remaining, float(upper))
    assert upper < Q(88, 1000)
    return upper


def certificate():
    upper = reciprocal_bound()
    assert V_BITS-2*100_000-25-1 > 85_500_000
    # A 100,000-term periodic character sum with an integer rounding interval.
    scale = 10**12
    chars = (0, 1, 0, -1, 0, -1, 0, 1)
    head = sum(chars[j % 8]*scale//j for j in range(1, 100001, 2))
    assert Q(head, scale)-Q(2, 100000) > Q(623, 1000)
    assert sum(Q(1, j*j) for j in range(1, 2048, 2))+Q(1, 4094) < Q(1234, 1000)
    # Separate one-sided logarithm ceilings from the original wheel certificate.
    part1 = exp_interval(Q(853_520_605_535, scale)+Q(84, 10**6))[1]
    part7 = exp_interval(Q(1_200_046_635_626, scale)+Q(84, 10**6))[1]
    multiplier = exp_interval(upper*Q(B, B-1))[1]
    overhead = Q(1234, 1000)*part1*part7*multiplier
    assert N < 25*2**23
    survival = 1-upper-Q(1, 2**100)
    path = (2*N-2)*SQUARE_SECONDS+Q(2*N-M-1, 1000)
    reserve = 75*86400+Q(LIVE, 1000)
    paid_tests = int((365*86400-reserve)//path)-1
    print("Euler overhead, gcd survival lower, proof attempts after replay",
          float(overhead), float(survival), paid_tests)
    for bits in (41_000_000, 42_700_000):
        if bits == 41_000_000:
            assert 2*bits+2*bits//25 < 85_500_000-1000
        assert 1+bits*HI < 2**25 and 2*bits+50 < 85_500_000-1000
        harmonic = Q(623, 2000)*bits*LO-1
        normalization = harmonic/overhead
        cap = (1/normalization+Q(1, 2**1000))/survival
        assert cap < Q(134, 10**8)
        tests = ceil(Q(1, 2)/cap)
        years = ((tests+1)*path+reserve)/(365*86400)
        print("Y bits, G lower, prime cap, one-year cap, tests, T4-years",
              bits, float(normalization), float(cap), float(paid_tests*cap), tests, float(years))
    for length, bits, threshold in ((85_500_000, 42_700_000, Q(134, 10**8)),
                                    (1_000_000, 499_000, Q(134, 10**6))):
        step_bits = N-M//2-55-18_900_000-length+1
        extra_log = Q(2*step_bits, 25*(B-1))
        adjusted = overhead*exp_interval(extra_log)[1]
        assert 2*bits+50 < length-1000
        mass = (Q(623, 2000)*bits*LO-1)/adjusted
        cap = (1/mass+Q(1, 2**1000))/survival
        assert cap < threshold
        tests = ceil(Q(1, 2)/cap)
        years = ((tests+1)*path+reserve)/(365*86400)
        print("General AP length bits, step bit bound, cap, nine attempts, tests, years",
              length, step_bits, float(cap), float(paid_tests*cap), tests, float(years))
    step_bits = N-M//2-55-18_900_000-DIGITS+1
    adjusted = overhead*exp_interval(Q(2*step_bits, 25*(B-1)))[1]
    for gap, bits, numerator, denominator in ((2, 2450, 3, 10), (3, 1280, 1, 12),
                                               (4, 660, 1, 41)):
        # cos(pi/q) <= 1-x²/2+x⁴/24 at x=3.14159/q.
        x = Q(314159, 100000*((1 << gap)+1))
        assert (1-x**2/2+x**4/24)**denominator*2**numerator < 1
        sections = DIGITS//(2*bits+2*gap)
        decay = sections*numerator//denominator
        assert 1+bits*HI < 2**11 and decay > 2*bits+22
        assert 512//gap >= 128 and 2*bits > 512
        error = Q(1, 2**(decay-2*bits-22))
        mass = (Q(623, 2000)*bits*LO-1)/adjusted
        cap = (1/mass+error)/survival
        print("Digit gap, sieve bits, Fourier decay, spare bits, one test, nine tests",
              gap, bits, decay, decay-2*bits-22, float(cap), float(9*cap))
        if gap <= 3:
            assert 9*cap < Q(1, 2)
    moment_cap(adjusted, survival)


def residue_peaks(k):
    """Maximum residue counts of Bin(2k,1/2) modulo each power through 256."""
    counts = [0]*256
    term = 1
    for j in range(2*k+1):
        counts[j % 256] += term
        term = term*(2*k-j)//(j+1)
    assert sum(counts) == 2**(2*k)
    peaks = {}
    for gap in range(8, 0, -1):
        peaks[gap] = max(counts)
        mid = len(counts)//2
        counts = [a+b for a, b in zip(counts[:mid], counts[mid:])]
    return peaks


def moment_cap(adjusted, survival):
    k, bits = 8192, 1100
    for gap, peak in residue_peaks(k).items():
        assert peak**8 * 2**(7*gap) <= 2**(16*k)
    assert 1+13*k < 2**17 and 1+2*bits*HI < 2**11
    assert 6**5 < 2**13 and 4*k*2*bits < DIGITS
    assert 10_000*Q(314159, 100000)**2 > 2*257**2*HI
    worst = None
    for j in range(26, 2*bits+1):
        tail = (DIGITS-4*k*j)//(j+16)
        # Denominator weight, block collision estimate, then the remaining digits.
        exponent = 66+1-j+Q(13*j, 125)+17+7+Q(j, 4)-Q(tail, 10_000)
        if worst is None or exponent > worst[0]:
            worst = exponent, j
    assert worst[0] < -42 and 2*bits < 2**12
    error = Q(1, 2**30)
    mass = (Q(623, 2000)*bits*LO-1)/adjusted
    cap = (1/mass+error)/(survival-error)
    folded_path = (2*N-2)*SQUARE_SECONDS
    folded_tests = int(((365-75)*86400-Q(LIVE, 1000))//folded_path)-1
    assert folded_tests == 10 and 10*cap < Q(1, 2)
    print("Gap eight, worst exponent and bin, cap, nine and ten tests",
          float(worst[0]), worst[1], float(cap), float(9*cap), float(10*cap))


def moment_controls():
    peaks = residue_peaks(2)
    masks = frequencies = 0
    for j in (1, 2, 3, 4):
        width = 2*j
        phases = [(t, d) for d in range(2**(j-1)+1, 2**j+1) if d % 2
                  for t in range(1, d) if gcd(t, d) == 1]
        for mask in range(1, 1 << width):
            positions = [i for i in range(width) if mask >> i & 1]
            values = [x for x in range(1 << width) if x & mask == x]
            sums = Counter(x+y for x, y in product(values, repeat=2))
            collisions = sum(n*n for n in sums.values())
            gaps = [b-a for a, b in zip(positions, positions[1:]+[width])]
            assert collisions <= prod(peaks[gap] for gap in gaps)
            masks += 1
            energy = sum(prod(cos(pi*(t*2**i % d)/d)**4 for i in positions)
                         for t, d in phases)
            assert energy <= (1+13*2)*2**width*collisions/len(values)**4+1e-10
            frequencies += len(phases)
    print("Collision masks and reduced frequency comparisons", masks, frequencies)


def small_checks():
    primes = primes_through(127)[1:]
    split = [p for p in primes if p % 8 in (1, 7)]
    local = 0
    for p in split:
        assert 1 < Q((2*p-1), (p-1)**2)/Q(2, p) < Q(p, p-2)
        for a in range(p):
            hits = sum((a*a-2*(8*x)**2) % p == 0 for x in range(p))
            assert hits == (1 if a == 0 else 2)
            for step in (3, p):
                common = gcd(step, p)
                hits = sum((a*a-2*(8*(1+step*x))**2) % p == 0 for x in range(p))
                if common > 1:
                    assert hits in (0, p)
                else:
                    assert hits == (1 if a == 0 else 2)
            local += p
    limit = 2048
    chars = (0, 1, 0, -1, 0, -1, 0, 1)
    coefficients = [0]*(limit+1)
    for d in range(1, limit+1, 2):
        for n in range(d, limit+1, 2*d):
            coefficients[n] += chars[d % 8]
    for n in range(1, limit+1, 2):
        left = n
        value = 1
        for p in primes:
            power = 0
            while left % p == 0:
                left //= p
                power += 1
            value *= (power+1 if chars[p % 8] == 1 else int(power % 2 == 0))
        if left > 1:
            value *= 1+chars[left % 8]
        assert value == coefficients[n]
    checks = 0
    for a, cut in product((127, 7*127, 17*127, 7*17*127), (31, 125, 301)):
        f, g, mu = {1: Q(1)}, {1: Q(1)}, {1: 1}
        for p in split:
            r = 1 if a % p == 0 else 2
            for d in list(f):
                if p*d <= cut:
                    f[p*d] = f[d]*Q(r, p)
                    g[p*d] = g[d]*Q(r, p-r)
                    mu[p*d] = -mu[d]
        total = sum(g.values())
        weights = {d: mu[d]*sum(g[e] for e in g if e % d == 0)/(total*f[d]) for d in g}
        assert weights[1] == max(map(abs, weights.values())) == 1
        assert sum(weights[d]*weights[e]*f[d]*f[e]/f[gcd(d, e)]
                   for d, e in product(weights, repeat=2)) == 1/total
        wheel = prod(p for p in split if p <= cut)
        for offset in (0, 1, 7):
            for j in range(128):
                norm = a*a-2*(8*(offset+60*j))**2
                square = sum(w for d, w in weights.items() if norm % d == 0)**2
                assert square >= int(gcd(norm, wheel) == 1)
                checks += 1
    print("Root trials, odd convolution coefficients, Selberg comparisons",
          local, limit//2, checks)


def digit_controls():
    masks = phases = histograms = 0
    for gap in (2, 3, 4):
        for bits in (1, 2, 3):
            width = 2*bits+2*gap
            # A path may skip at most gap-1 consecutive positions.
            for modulus in range(3, 2**(2*bits), 2):
                for phase in range(1, modulus):
                    residue = phase
                    run = longest = 0
                    for _ in range(width):
                        far = min(residue, modulus-residue)*(2**gap+1) >= modulus
                        run = run+1 if far else 0
                        longest = max(longest, run)
                        residue = 2*residue % modulus
                    # Every legal mask hits this forced run of large distances.
                    assert longest >= gap
                    phases += 1
        width = 8
        for mask in range(1 << width):
            if any((mask >> j) % (1 << gap) == 0 for j in range(width-gap+1)):
                continue
            masks += 1
            positions = [j for j in range(width) if mask >> j & 1]
            for modulus in (3, 5, 7, 9, 15):
                counts = [1]+[0]*(modulus-1)
                for j in positions:
                    counts = [n+counts[(r-2**j) % modulus] for r, n in enumerate(counts)]
                envelope = max(prod(abs(cos(pi*(2**j*t % modulus)/modulus)) for j in positions)
                               for t in range(1, modulus))
                discrepancy = max(abs(n/sum(counts)-1/modulus) for n in counts)
                assert discrepancy <= envelope+1e-12
                histograms += 1
    print("Free digit masks, exact phase paths, histograms", masks, phases, histograms)


if __name__ == "__main__":
    small_checks()
    digit_controls()
    moment_controls()
    certificate()
