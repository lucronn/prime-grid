"""Shared affine row starts, pooled survivor caps and reduced screen checks."""
from fractions import Fraction
from itertools import combinations, product
from math import comb, factorial, gcd, isqrt, prod
from random import Random
from time import process_time

from flint import arb, ctx, fmpz

from grid_affine_depth import mertens
from grid_order_new_theta36_screenyield import N, TWO, WIDTHS, prove
from grid_strip_holdout import small_primes


FIELD = (1 << 61) - 1
LOG_K = N - 110_948_864 - 61
CASES = (
    (512, 318_000, 37, 3_570_000),
    (256, 645_000, 38, 3_525_000),
    (256, 645_000, 40, 3_350_000),
    (16_384, 9_752, 40, 3_237_000),
    (64, 2_930_000, 46, 3_305_000),
    (16_384, 9_752, 46, 2_815_200),
    (16_384, 9_752, 50, 2_590_000),
)


def checks():
    assert fmpz(FIELD).is_prime() and LOG_K == 221_243_885
    error = 6*TWO**(61-143) + 2*TWO**(44+61-160)
    assert error < TWO**-53
    assert (1-error)*N/(N+2) > 1-TWO**-26
    assert (1+error)*(1+TWO**-492) < 1+TWO**-52
    gap = prod(1+arb(1)/(p*(p-1)) for p in small_primes(100_000)
               if p > 2)*(arb(1)/100_000).exp()
    z = 110_620_000
    a = 1/(N*TWO.log())
    rounding = (1+z*TWO.log())**2*TWO**(2*z-LOG_K)
    pair = 2*(1+TWO**-492)**2*gap*(arb(N)/z)**2+rounding/a**2
    assert pair < 24 and rounding < TWO**-3700
    assert 2*mertens(50)[1].log() < 10
    assert arb(10)**256/factorial(256)+257*TWO**(51*256-LOG_K) < TWO**-820
    half = (N+44)//2
    harmonic = 1+half*TWO.log()
    shared = 79*(harmonic+TWO**(half-LOG_K))*TWO**(1-WIDTHS[-1])
    ordinary = harmonic*TWO**-512+TWO**(576+8000-(1 << 15))+TWO**(half-LOG_K)
    outside = TWO**(64+2*(1 << 22)-LOG_K)
    false_pass = 200_000_000*(shared+ordinary+outside)
    assert false_pass < TWO**-450
    print("Euler false-pass union bound after the 8000-bit allowance", false_pass.str(12))
    log_y = 46*TWO.log()
    updates = 16_384*TWO**46*(1-arb("0.05")/log_y**2)/log_y
    assert updates > 36*10**15
    print("Gap average, pair multiplier, marginal discrepancy",
          gap.str(13), pair.str(13), error.str(10))

    for rows, width, bits, cap in CASES:
        count = rows*width
        assert count < 200_000_000 and bits <= 50 and width < 1 << 22
        mean = width*a
        hit = mean*(1-TWO**-26)-12*mean**2
        dependence = comb(rows, 2)*mean*(1+TWO**-52)/FIELD
        survival = count/mertens(bits)[0]+TWO**-700
        variance = survival*(1+arb(rows-1)/FIELD)
        assert 0 < hit < 1 and cap > survival
        loss = variance/(4*cap*(cap-survival))
        success = 1-(1-hit)**rows-dependence-loss-TWO**-41
        assert success > arb("0.5")
        writes = cap*N*(N-1)/(8*320_000_000_000*365*86400)
        print("Rows, width, depth, positions, cap, mean upper, dependence, cap loss, success, write years",
              rows, width, bits, count, cap, survival.str(15), dependence.str(8),
              loss.str(9), success.str(16), round(writes, 2))


def exact_control():
    """Exhaust all start pairs for a small prime power, including coincident row indices."""
    field = 5
    modulus = field**2
    rows = 7
    q = 11
    width = 9
    positions = [[1+q*(modulus+i+j) for j in range(width)] for i in range(modulus)]
    prime = [int(any(fmpz(n).is_prime() for n in line)) for line in positions]
    counts = [sum(gcd(n, 210) == 1 for n in line) for line in positions]
    for values in (prime, counts):
        mean = Fraction(sum(values), modulus)
        variance = sum((v-mean)**2 for v in values)/modulus
        translated = [Fraction(sum(values[(z+t*v) % modulus] for t in range(field)), field)
                      for z in range(modulus) for v in range(modulus)]
        assert sum((v-mean)**2 for v in translated)/len(translated) == variance/field
        if values is prime:
            success = 1-sum((1-v)**rows for v in translated)/len(translated)
            assert success >= 1-(1-mean)**rows-comb(rows, 2)*variance/field
            print("Exact cyclic control", mean, success)


def strike(offset, q, modulus, z, v, indices, width, primes):
    """One set of large reductions per prime. All row corrections have small operands."""
    wraps = [(z+t*v)//modulus for t in indices]
    assert all(0 <= w <= t for w, t in zip(wraps, indices, strict=True))
    flags = [bytearray([1])*width for _ in indices]
    for p in primes:
        if q % p == 0:
            continue
        start = (-pow(q, -1, p)-offset-z) % p
        slope = v % p
        period = modulus % p
        for t, w, row in zip(indices, wraps, flags, strict=True):
            first = (start-t*slope+w*period) % p
            if first < width:
                row[first::p] = bytes(1+(width-1-first)//p)
    return flags


def exact_trim():
    """Enumerate every index tuple and every survivor subset, weighting grids equally."""
    q, offset, modulus, field = 11, 12, 9, 3
    for wheel, cap in ((6, 3), (210, 2)):
        sizes = []
        before = subsets = 0
        after = Fraction()
        for z, v in product(range(modulus), repeat=2):
            for t1, t2 in product(range(field), repeat=2):
                values = [1+q*(offset+(z+t*v) % modulus+j)
                          for t in (t1, t2) for j in range(4)]
                eligible = [n for n in values if gcd(n, wheel) == 1]
                marked = [all(n % d for d in range(2, isqrt(n)+1)) for n in eligible]
                size = len(eligible)
                keep = min(cap, size)
                successes = sum(any(selection) for selection in combinations(marked, keep))
                draws = comb(size, keep)
                assert successes == draws-comb(size-sum(marked), keep)
                retained = Fraction(successes, draws)
                assert any(marked)-retained <= Fraction(max(0, size-cap), cap)
                sizes.append(size)
                subsets += draws
                before += any(marked)
                after += retained
        grids = len(sizes)
        mean = Fraction(sum(sizes), grids)
        variance = sum((size-mean)**2 for size in sizes)/grids
        assert mean < cap
        bound = variance/(4*cap*(cap-mean))
        assert 0 < (before-after)/grids <= bound
        print("Wheel, cap, grids, subsets, before, after, loss, variance bound",
              wheel, cap, grids, subsets, Fraction(before, grids), after/grids,
              (before-after)/grids, bound)


def trimmed_search(factors, q, offset, modulus, step, primes):
    """Use a fresh grid each time, sampling occurrences without replacement."""
    rng = Random(881_041)
    trials, width, cap = 128, 36, 9
    overflows = before = losses = tests = passes = proofs = 0
    for _ in range(trials):
        z, v = rng.randrange(modulus), rng.randrange(modulus)
        indices = [rng.randrange(step) for _ in range(3)]
        flags = strike(offset, q, modulus, z, v, indices, width, primes)
        pool = []
        for t, row in zip(indices, flags, strict=True):
            h = offset+(z+t*v) % modulus
            pool.extend(1+q*(h+j) for j, live in enumerate(row) if live)
        selected = list(range(len(pool)))
        if len(pool) > cap:
            overflows += 1
            selected = rng.sample(selected, cap)
        assert len(set(selected)) == min(len(pool), cap)
        prime = [bool(fmpz(n).is_prime()) for n in pool]
        before += any(prime)
        retained = any(prime[i] for i in selected)
        losses += any(prime) and not retained
        expected = next((i for i in selected if prime[i]), None)
        nominated = None
        for i in selected:
            n = pool[i]
            tests += 1
            sign = 1 if n % 8 in (1, 7) else n-1
            if pow(2, (n-1)//2, n) != sign:
                continue
            nominated = i
            passes += 1
            base = rng.randrange(1, n)
            proof = prove(n, factors, 1, base)
            assert proof == (prime[i] and all(pow(base, (n-1)//p, n) != 1 for p in factors))
            proofs += proof
            break
        assert nominated == expected
    assert 0 < losses < overflows < trials and tests <= trials*cap and passes == before-losses
    print("Trim draws, oversize, initial hits, lost hits, tests, nominations, proofs",
          trials, overflows, before, losses, tests, passes, proofs)


def reduced():
    rng = Random(820_449)
    primes = list(small_primes(997))
    wheel = prod(primes)
    factors = [65_521, 65_519, 65_497]
    assert all(fmpz(p).is_prime() for p in factors)
    q = prod(factors)*factors[0]
    target = 1 << 180
    step = 8191
    assert fmpz(step).is_prime() and 3*target < q**3
    modulus = 1
    while modulus*step*q <= target:
        modulus *= step
    offset = (target+q-1)//q
    total = survivors = passes = primes_seen = proofs = 0
    elapsed = 0
    for v in (0, 1, modulus-1, rng.randrange(modulus)):
        z = rng.randrange(modulus)
        indices = [0, 1, step-1, 1]+[rng.randrange(step) for _ in range(28)]
        width = 512
        started = process_time()
        flags = strike(offset, q, modulus, z, v, indices, width, primes)
        elapsed += process_time()-started
        for t, row in zip(indices, flags, strict=True):
            h = offset+(z+t*v) % modulus
            for j, live in enumerate(row):
                n = 1+q*(h+j)
                assert target < n < 2*target
                assert live == (gcd(n, wheel) == 1)
                total += 1
                prime = bool(fmpz(n).is_prime())
                primes_seen += prime
                if not live:
                    assert not prime
                    continue
                survivors += 1
                if pow(2, (n-1)//2, n) == pow(-1, (n*n-1)//8, n):
                    passes += 1
                    base = rng.randrange(1, n)
                    proof = prove(n, factors, 1, base)
                    assert proof == (prime and all(pow(base, (n-1)//p, n) != 1 for p in factors))
                    proofs += proof
                else:
                    assert not prime
    print("Reduced positions, survivors, primes, Euler passes, proofs, screen CPU",
          total, survivors, primes_seen, passes, proofs, round(elapsed, 6))
    trimmed_search(factors, q, offset, modulus, step, primes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 192
    ctx.threads = 1
    checks()
    exact_control()
    exact_trim()
    reduced()
