"""Certificates and small arithmetic replays for the negative quadratic Proth family."""

from fractions import Fraction as F
from itertools import combinations
from math import ceil, gcd, isqrt, log, log1p, prod
from time import process_time

from flint import ctx, fmpz

from cf_sieve import prime_quotients
from character import jacobi
from cubic_orientation import crt
from cycle_bit import SQUARE_SECONDS
from probe import EULER, HI, LO, check_constants
from quadratic_queries import LIVE
from quadratic_schedule import FALSE, exchangeable
from structure import primes_through

M = 166_096_422
B = 2**25
GAP = 52
E = M-GAP


def bounds():
    check_constants()
    assert M % 2 == E % 2 == 0
    assert 2*LIVE < B and 2*(2*LIVE)**2 <= 2**GAP < 8*(2*LIVE)**2
    assert 25*((2*LIVE)**2+LIVE) < 4*2**GAP
    assert (3*LIVE-1)*2**27 > 2**GAP
    low, high = 2*M-27, 2*M-2
    assert 3010299956639811*low > 99_999_999*10**16
    counts, _ = prime_quotients(25)
    weight = sum(i*(counts[2**i]-counts[2**(i-1)]) for i in range(2, 26))
    assert weight == 49_323_715
    free = E+23-weight
    assert LIVE > 2**23+1 and 3*(free-500) > 2*M
    print("N lower/upper bits, m, e, rho, wheel primes, wheel bits upper, start bits lower",
          low, high, M, E, M+E, counts[B]-1, weight, free)
    assert M+E-3-2*(M//2-2) > M//2+100
    # Rosser-Schoenfeld upper bound for the inverse product through B.
    product_bound = EULER*25*HI*(1+1/(2*(25*LO)**2))
    assert product_bound < 32
    # W > 2^free and w <= 2^100. Enlarge the interval by one whole modulus.
    small = 2*product_bound*(1+F(1, 2**100))/((free-200)*LO)
    assert small < F(8, 10**7)
    risk = LIVE*(small/B+F(1, 2**100)+F(5, 2**500))
    assert risk < FALSE
    print("BT coefficient, false-hit upper risk", float(small), float(risk))
    print("Unordered slot pairs", LIVE*(LIVE-1)//2)
    sample, calls = exchangeable()
    rate = 1.7810724*25/high
    median = ceil(log(.5)/log1p(-rate))
    # Binary powering, no more than m extra multiplies in the initial odd part.
    path = (high+M)*SQUARE_SECONDS
    seconds = F(365*86400)
    preparation = 75*86400+F(LIVE, 1000)
    print("Equal-rate model per slot, mean, median tests", rate, rate*LIVE, median)
    for multiplier in (1, 2, 3):
        cost = multiplier*path
        room = seconds-preparation-2*cost
        print("Rate multiple, path days, direct years, spare days, per-position full/sample, days/call",
              multiplier, float(cost/86400), float((preparation+(median+1)*cost)/seconds),
              float(room/86400), float(room/LIVE), float(room/sample),
              float(room/(86400*calls)), float(room/(86400*129)))


def positive_pairs(n):
    return sum(1 for d in range(1, isqrt(n)+1) if n % d == 0)


def theta(n):
    """All x,y > 0 with x odd and x^2+8y^2=n."""
    return [(isqrt(n-8*y*y), y) for y in range(1, isqrt((n-1)//8)+1)
            if isqrt(n-8*y*y)**2 == n-8*y*y]


def check_parity():
    matched = false = primes = 0
    first = []
    for n in range(9, 16385, 8):
        if isqrt(n)**2 == n:
            continue
        pairs = positive_pairs(n)
        assert len(theta(n)) % 2 == pairs % 2
        matched += 1
        if fmpz(n).is_prime():
            assert pairs == 1
            primes += 1
        elif pairs % 2:
            false += 1
            if len(first) < 4:
                first.append(n)
            odd = [(int(p), int(e)) for p, e in fmpz(n).factor() if e % 2]
            assert len(odd) == 1 and odd[0][1] % 4 == 1
    print("Nonsquares, primes, false positives, examples", matched, primes, false, first)


def progression(m, count):
    d = 1 << m
    c = 4
    while 8*c*(2*count)**2 <= d:
        c *= 4
    assert 2*c*(2*count)**2 <= d
    primes = primes_through(max(2*count, 5))[1:]
    start, step = 1, 2
    for r in primes:
        target = 3*d*c if r == 5 else next(a for a in range(2, r) if jacobi(a, r) == -1)
        residue = (target-1)*pow(d, -1, r) % r
        start = crt(start, step, residue, r)
        step *= r
    lower = c*((2*count)**2-count)
    upper = c*((2*count)**2+count)
    first = lower+(start-lower) % step
    return c, primes, range(first, upper, step)


def odd_squares(t, multiplier):
    return [multiplier*x*x for x in range(1, isqrt(t//multiplier)+1, 2)]


def layers(t, scale):
    """Separate the y=2^j v layers using the odd-square series."""
    odd = set(odd_squares(t, 1))
    output = {}
    factor = 8
    while factor < t:
        for z in odd_squares(t, factor):
            for s in range(1, isqrt((t-z)//scale)+1, 2):
                if t-z-scale*s*s in odd:
                    output[s] = output.get(s, 0)+1
        factor *= 4
    return output


def root_layer(t, m, c, j):
    """At most one positive odd v per x when the 2-adic modulus is long enough."""
    gamma = 3+2*j
    scale = (1 << m)*c
    modulus = scale >> gamma
    size = isqrt(t >> gamma)
    assert 4*size < modulus
    step = 1 << (gamma-1)
    answers = set()
    probes = 0
    for h in range(1, (isqrt(t)+1)//step+1, 2):
        for x in (step*h-1, step*h+1):
            if x*x >= t:
                continue
            probes += 1
            value = (t-x*x) >> gamma
            if value % 8 != 1:
                continue
            # Lift the solution one bit at a time, keeping both signs and the half-shift.
            roots = [1, 3, 5, 7]
            level = 8
            while level < modulus:
                roots = [a for r in roots for a in (r, r+level)
                         if (a*a-value) % (2*level) == 0]
                level *= 2
            candidates = [v for v in roots if v <= size]
            assert len(candidates) <= 1
            for v in candidates:
                if value <= v*v:
                    continue
                sq = (value-v*v)//modulus
                s = isqrt(sq)
                if s % 2 and s*s == sq:
                    answers.add((s, x, v << j))
    return answers, probes


def check_block(m, count, c, primes, k):
    d = 1 << m
    scale = d*c
    t = 1+d*k
    assert k % 2 and k < d and isqrt(t//scale) in (2*count-1, 2*count)
    assert all(jacobi(t, r) == -1 for r in primes)
    slopes = list(range(1, 2*count, 2))
    wheel = prod(primes)
    numbers = [t-scale*s*s for s in slopes]
    assert all(gcd(n, wheel) == 1 for n in numbers)
    assert all(gcd(a, b) == 1 for a, b in combinations(numbers, 2))
    labels = []
    for s, n in zip(slopes, numbers):
        witness = next((p for p in primes if s % p == 0), 5)
        assert jacobi(witness, n) == -1 and n % 8 == 1 and n > d
        label = pow(witness, (n-1)//2, n) == n-1
        assert label == bool(fmpz(n).is_prime())
        labels.append(label)
    groups = probes = 0
    if m <= 16:
        counts = layers(t, scale)
        expected = {}
        for s, n in zip(slopes, numbers):
            solutions = theta(n)
            assert len(solutions) == counts.get(s, 0)
            assert len(solutions) % 2 == positive_pairs(n) % 2
            for x, y in solutions:
                j = (y & -y).bit_length()-1
                expected.setdefault(j, set()).add((s, x, y))
                if 4*t < d*d-4*d:
                    assert 3+2*j < m
        # Group the unrestricted signed theta progression in both directions.
        for bits in range(count.bit_length()+1):
            width = 2**bits
            for residue in range(width):
                first = -(count//2)
                start = first+(residue-first) % width
                indices = range(start, first+count, width)
                total = sum(counts.get(abs(1+4*i), 0) for i in indices)
                direct = sum(positive_pairs(n) for s, n in zip(slopes, numbers)
                             if (s if s % 4 == 1 else -s) % (4*width) == 1+4*residue)
                assert total % 2 == direct % 2
                groups += 1
        for j in range(m//2-1):
            gamma = 3+2*j
            if 4*isqrt(t >> gamma) < scale >> gamma and scale >> gamma >= 8:
                answers, tested = root_layer(t, m, c, j)
                assert answers == expected.get(j, set())
                probes += tested
    return sum(labels), groups, probes


def blocks():
    start = process_time()
    totals = [0]*5
    for count in (3, 4, 5, 6, 7, 8, 9, 10, 11, 12):
        for m in range(10, 45, 2):
            if 8*(2*count)**2 > 2**m:
                continue
            c, primes, starts = progression(m, count)
            if not starts:
                continue
            for k in sorted({starts[0], starts[len(starts)//2], starts[-1]}):
                hits, groups, probes = check_block(m, count, c, primes, k)
                totals[0] += 1
                totals[1] += count
                totals[2] += hits
                totals[3] += groups
                totals[4] += probes
    print("Blocks, slots, proved primes, group checks, root probes, CPU", totals, process_time()-start)


if __name__ == "__main__":
    ctx.threads = 1
    bounds()
    check_parity()
    blocks()
