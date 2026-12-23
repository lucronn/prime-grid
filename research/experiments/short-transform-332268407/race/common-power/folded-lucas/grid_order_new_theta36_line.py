"""Parity on affine lines. Bound the search and check exact reduced selectors."""
from collections import Counter
from math import gcd, isqrt, prod
from random import Random
from time import process_time

from flint import arb, ctx, fmpz

from grid_affine_depth import BITS, FACTORS, LEAVES, M, N, TWO, W, primary
from grid_affine_root_mass import FAILURE, prime_windows
from grid_circle_certified import verify
from grid_parallel_sqjointcmread import euler
from grid_radial_smooth_pnt import MAX_SMALL_CONDUCTOR
from grid_strip_holdout import small_primes


K_BITS = N - BITS*LEAVES - (4*W).bit_length()


def raw_rates():
    """Moments before conditioning on any acceptance criterion."""
    density, gap, low, high, _, _, loss = primary()
    prime_windows()
    assert 4*W*2**25 < 2**60 and K_BITS == 221_243_920
    assert (N + 2)//2 == 166_096_406 and N % 2 == 0
    exceptional = MAX_SMALL_CONDUCTOR//(4*W)+1
    assert exceptional == 668
    mean = density/(N*TWO.log())
    pair = (1+TWO**-18)*(1+TWO**-58)**2*(gap+arb("2.003")*arb("1.234")/exceptional)
    assert pair < arb("1.015")
    # n = prime * m^2. The shifted prime estimate handles m <= 2^1000.
    tail = TWO**-1000 + TWO**(166_096_406-K_BITS)
    harmonic = arb.pi()**2/6 * prod(1-arb(1)/p**2 for p in FACTORS)-1
    false = mean*(1+TWO**-492)*(1+TWO**-115)*N/(N-2000)*harmonic + tail
    assert false/mean < arb("0.010374")
    print("Prime density, pair factor, composite upper, relative",
          *(a.str(14) for a in (mean, pair, false, false/mean)))
    return low/M, high/M, mean**2*pair, false, loss+FAILURE


def screens():
    """Finite products rounded upwards, and one bound on unusually smooth strides."""
    t = 100
    moment = prod(1+((arb(p)/(p-1))**t-1)/p for p in small_primes(10000) if p > 19)
    tail = arb(t)/10000
    bad = moment*(tail*tail.exp()).exp()/arb("1.11")**t
    assert bad < arb("0.002754")
    print("Large stride inflation probability upper", bad.str(12))
    fixed = 1 << 60
    high = fixed
    bits = 0
    bounds = {0: (arb(0), arb(0))}
    for p in small_primes(1 << 24):
        if p <= 19:
            continue
        if p > 1 << 16 and 16 not in bounds:
            bounds[16] = (arb(high)/fixed, bad)
        bits += p.bit_length()
        high -= high//p
    bounds[24] = (arb(high)/fixed, bad)
    assert bits+1000 < K_BITS and 24 < BITS-1
    print("Primorial bit bound, survival upper at 16 and 24", bits,
          bounds[16][0].str(14), bounds[24][0].str(14))
    return bounds


def campaign(rates, screen, levels, split, multiplier, minimum):
    """A group query followed, on odd parity, by at most j bisections."""
    low, high, second, false, loss = rates
    survival, bad = screen
    bits = max(i+1+j for i, j in enumerate(levels))
    miss = arb(1)
    labels = 0
    for number, j in enumerate(levels):
        pieces = 2 if number < split else 1
        capacity = (1 << j)//pieces
        width = min(19_000_000, capacity*multiplier//100)
        assert 0 < width <= 2**25 and width*high < arb("0.5")
        odd = width*low-width**2*second
        if multiplier > 100:
            expected = width*survival*arb("1.11")
            assert 0 < expected < capacity
            odd -= width*high*bad + expected/(capacity-expected)**2 + TWO**-1000
        assert 0 < odd < arb("0.5")
        hit = 2*odd*(1-odd) if pieces == 2 else odd
        miss *= 1-hit
        labels += pieces*width
    chance = 1-miss-labels*false-loss
    assert chance > arb(minimum)
    print("Bits, groups, split groups, labels, odd lower, false upper, net lower",
          bits, len(levels), split, labels, (1-miss).str(12),
          (labels*false).str(12), chance.str(12))


def coefficients(length):
    """Check both series against an independent prime times square enumeration."""
    binary = euler(1, length, 2)
    for stride in (4, 8):
        binary = binary.mul_low(euler(stride, length, 2), length)
    e = euler(1, 4*length, 4)
    square = e.mul_low(e, 4*length)
    fourth = square.mul_low(square, 4*length)
    maximum = 24*(length-1)+13
    marked = bytearray(length)
    primes = 0
    for p in small_primes(maximum):
        if p % 24 != 13:
            continue
        primes += 1
        for m in range(1, isqrt(maximum//p)+1, 2):
            if m % 3 == 0:
                continue
            core, exponent = m, 0
            while core % p == 0:
                core //= p
                exponent += 1
            if exponent % 2 == 0:
                index = (p*m*m-13)//24
                assert not marked[index]
                marked[index] = 1
    for i, bit in enumerate(marked):
        assert int(binary[i]) == bit and int(fourth[4*i+2]) == 2*bit
    assert marked[(37*23**2-13)//24] and not marked[(13**3-13)//24]
    print("Coefficients, primes, composite marks", length, primes, sum(marked)-primes)
    return binary, marked


def locate(lines, binary, marked, cutoff, capacity, counts):
    """Read only raw intervals. The sieve supplies ranks and split points."""
    retained = []
    for line in lines:
        ranks = [i for i, n in enumerate(line) if gcd(n, cutoff) == 1]
        if 0 < len(ranks) <= capacity:
            retained.append((line, ranks))
        else:
            counts["empty or oversized"] += 1

    def read(intervals):
        # The coefficient at the maximum endpoint has selector exponents
        # target-(n-13)/24. Repeated exponents cancel in characteristic two.
        target = max((line[-1]-13)//24 for line in intervals)
        selector = set()
        check = 0
        for line in intervals:
            shift = target-(line[-1]-13)//24
            stride = (line[1]-line[0])//24 if len(line) > 1 else 1
            selector.symmetric_difference_update(range(shift, shift+len(line)*stride, stride))
            for n in line:
                check ^= marked[(n-13)//24]
        bit = sum(int(binary[target-exp]) for exp in selector) % 2
        assert bit == check
        counts["queries"] += 1
        counts["two intervals"] += len(intervals) == 2
        return bit

    if not retained or not read([line for line, _ in retained]):
        return None
    if len(retained) == 2 and not read([retained[0][0]]):
        retained = retained[1:]
    line, ranks = retained[0]
    start = 0
    while len(ranks) > 1:
        mid = len(ranks)//2
        stop = ranks[mid]
        if read([line[start:stop]]):
            ranks = ranks[:mid]
        else:
            start = stop
            ranks = ranks[mid:]
    return line[ranks[0]]


def finite_checks():
    binary, marked = coefficients(1 << 16)
    q = 127
    x = 1 << 18
    step = 24*q
    k = (x+step-1)//step
    rng = Random(2310)
    counts = Counter()
    for trial in range(1024):
        pieces = 1+trial % 2
        capacity = 8
        width = 12 if trial % 4 >= 2 else 8
        cutoff = prod(small_primes(19)) if width > capacity else 1
        lines = []
        for _ in range(pieces):
            a = rng.randrange(k, 2*k)
            b = rng.randrange(1, k//width+1)
            line = [1+12*q+step*(a+i*b) for i in range(width)]
            assert x < line[0] < line[-1] < 3*x < q**3
            lines.append(line)
        before = counts["queries"]
        answer = locate(lines, binary, marked, cutoff, capacity, counts)
        assert counts["queries"]-before <= 4+(pieces == 2)
        prime = {n: bool(fmpz(n).is_prime()) for line in lines for n in line}
        clean = all(marked[(n-13)//24] == prime[n] for n in prime)
        if clean:
            retained = [line for line in lines
                        if sum(gcd(n, cutoff) == 1 for n in line) <= capacity]
            odd = sum(prime[n] for line in retained for n in line) % 2
            assert (answer is not None) == bool(odd)
            assert answer is None or prime[answer]
            counts["clean"] += 1
        if answer is not None:
            assert gcd(answer, cutoff) == 1
            proof = verify(answer, (q,), 2)
            assert not proof or prime[answer]
            counts["proposals"] += 1
            counts["composite"] += not prime[answer]
            counts["proofs"] += proof
            counts["base misses"] += prime[answer] and not proof
    print("Reduced groups", trial+1, dict(counts))
    assert counts["queries"] == 2643 and counts["two intervals"] == 462
    assert counts["clean"] == 501 and counts["proposals"] == 506
    assert counts["proofs"] == 399 and counts["composite"] == 107


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 192
    ctx.threads = 1
    started = process_time()
    parameters = raw_rates()
    bounds = screens()
    campaign(parameters, bounds[0], [24, 24, 23, 22], 0, 100, "0.55445")
    campaign(parameters, bounds[0], range(24, 15, -1), 1, 100, "0.50013")
    campaign(parameters, bounds[16], range(23, 17, -1), 0, 298, "0.53073")
    campaign(parameters, bounds[24], range(22, 17, -1), 1, 448, "0.50468")
    campaign(parameters, bounds[24], range(22, 17, -1), 2, 448, "0.50712")
    finite_checks()
    print("CPU seconds", round(process_time()-started, 3))
