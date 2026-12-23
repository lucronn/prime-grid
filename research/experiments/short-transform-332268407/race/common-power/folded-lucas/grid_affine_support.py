"""Bound false marks in an affine prime search and check the cost of generating one."""
from itertools import pairwise
from math import gcd, isqrt
from random import Random

from flint import arb, ctx, fmpz

from grid_affine_depth import (BITS, D_BITS, LEAVES, M, MAX_SMALL_CONDUCTOR,
                               N, SHRINK, TWO, W, primary)
from grid_circle_certified import verify
from grid_strip_holdout import small_primes


WIDTH = 1 << 22
LINES = 16
BANDS = (20, 33, 1024, 65_536, 1_000_000, 8_000_000, 32_000_000,
         64_000_000, 128_000_000, (N+2)//2)


def reciprocal_bounds(t, primes):
    """One upper bound for each band of primes 1 mod 2^t."""
    m = 1 << t
    start, cutoff = BANDS[:2]
    assert m < 10_000 and 2**cutoff > 8_000_000_000
    log_two = TWO.log()
    yield sum(arb(1)/p for p in primes if p % m == 1)
    # Brun–Titchmarsh on the gap before the explicit theta estimate applies.
    yield arb(4)/m * (1/((cutoff-t)*log_two) + (arb(cutoff-t)/(start-t)).log())
    for lo, hi in pairwise(BANDS[1:]):
        lower = lo*log_two
        yield 2*(arb(hi)/lo).log()/m + (1/lower + 2/lower**2)/840


def composite_bound(t, primes, density):
    """Upper mean of composite labels admitting a short root, on one line."""
    masses = list(reciprocal_bounds(t, primes))
    total = sum(masses)
    inflation = (total + arb(1)/((1 << t)-1)).exp()
    assert BANDS[-1]*2 == N+2 and D_BITS < N
    cost = arb(0)
    for upper, mass in zip(BANDS, masses, strict=True):
        level = (D_BITS-upper)//2-1024
        assert 0 < level <= BANDS[-1]
        assert upper+2*level-D_BITS <= -2048
        cost += mass/(level*TWO.log())
    rounding = len(BANDS)*TWO**-2048
    contaminated = WIDTH*(density*(1+TWO**-492)*inflation*cost+rounding)
    return total, contaminated


def bounds():
    density, gap, low, high, _, _, loss = primary()
    assert WIDTH*LINES == 2**26 and WIDTH*SHRINK == 2**40
    assert W*2**9*WIDTH < 2**60
    assert N-BITS*LEAVES-(W*2**9).bit_length()-41 > D_BITS
    assert 2*N*(1+TWO**-492)/D_BITS < arb("3.003")
    exceptional = MAX_SMALL_CONDUCTOR//(4*W)+1
    assert exceptional == 668 and loss < TWO**-53
    low *= arb(WIDTH)/M
    high *= arb(WIDTH)/M
    enlargement = 1+TWO**-18
    pairs = high**2*enlargement*(gap+arb("2.003")*arb("1.234")/exceptional)
    prime_hit = low-pairs/2
    print("Prime mean lower, factorial moment upper, prime hit lower", low, pairs, prime_hit)
    primes = list(small_primes(1 << BANDS[0]))
    for t in (7, 8, 9, 10):
        reciprocal, contaminated = composite_bound(t, primes, density)
        mixed = high*enlargement*gap*contaminated
        # The count modulo h may vanish on a line with at least h primes.
        h = (1 << (t-1))-1
        clean = prime_hit-mixed-pairs/(h*(h-1))
        assert 0 < clean < clean+contaminated < 1
        first = clean/(clean+contaminated)*(1-(1-clean-contaminated)**LINES)-loss
        whole = (1-contaminated)**LINES-(1-prime_hit)**LINES-loss
        print("t, reciprocal sum, composite mean, mixed, first line, whole grid",
              t, *(a.str(13) for a in (reciprocal, contaminated, mixed, first, whole)))
        if t == 7:
            assert first < arb("0.5")
        if t == 8:
            assert first > arb("0.571")
        if t == 10:
            assert whole > arb("0.628")
    # For x^128 = -1, one specialized rational formula of depth d can
    # cover fewer than 2^(8+d) distinct prime labels per position.
    start_bits = N-BITS*LEAVES-(W*128).bit_length()
    assert 128*(N+3)+1 < 256*N
    assert start_bits == 221_243_915
    print("Necessary depth plus rounded-up log2 library size", start_bits-26-8)
    print("Direct prefix squarings lower, check squarings, total", N-8, 7, N-1)


def exhaustive():
    """Compare direct root counts with an independent residue sieve on small labels."""
    cases = marked = false_marks = 0
    for t in (3, 4, 5, 8, 10):
        m = 1 << t
        for n in range(m+1, 4097, m):
            count = sum(pow(x, m//2, n) == n-1 for x in range(n))
            allowed = all(p % m == 1 or n % p for p in small_primes(isqrt(n)))
            prime = bool(fmpz(n).is_prime())
            assert bool(count) == allowed and (allowed or not prime)
            if t == 8:
                assert count % 127 == int(allowed)
            if prime:
                assert count == m//2
            cases += 1
            marked += bool(count)
            false_marks += bool(count) and not prime
    for n, expected in ((257**2, 128), (257*769, 128**2)):
        count = sum(pow(x, 128, n) == n-1 for x in range(n))
        assert not fmpz(n).is_prime() and count == expected and count % 127 == 1
    print("Directly enumerated small labels, marked, composite marks",
          cases, marked, false_marks)


def locate(flags):
    """Descend from a nonzero count modulo 127, querying only the left child."""
    if sum(flags) % 127 == 0:
        return None
    lo, hi = 0, len(flags)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if sum(flags[lo:mid]) % 127:
            hi = mid
        else:
            lo = mid
    assert flags[lo]
    return lo


def scaled_lines(q, bits):
    """Check the mark, base-three construction and final certificate independently."""
    rng = Random(2310)
    m, width = 256, 8
    step = 3*m*q
    offset = 1+m*q*pow(m*q, -1, 3)
    assert offset % 12 == 5
    lower = 1 << bits
    start = (lower+step-1)//step
    assert 3*lower < q**3 and fmpz(q).is_prime()
    # All eligible numbers are 1 mod m. Once all small prime divisors
    # are 1 mod m, the single possible larger prime must be too.
    flags = bytearray([1])*(3*start)
    for p in small_primes(isqrt(3*lower)):
        if p % m != 1 and step % p:
            i = -offset*pow(step, -1, p) % p
            flags[i::p] = bytes(len(range(i, len(flags), p)))
    hits = contaminated = mixed = successes = 0
    primes = marks = positions = 0
    for _ in range(128):
        selected = None
        for _ in range(LINES):
            a = rng.randrange(start, 2*start)
            b = rng.randint(1, start//(4*width))
            choices = []
            line = flags[a:a+b*width:b]
            located = locate(line)
            for i in range(width):
                k = a+i*b
                n = offset+step*k
                assert lower < n < 3*lower and n % 12 == 5
                prime = bool(fmpz(n).is_prime())
                root = pow(3, (n-1)//m, n)
                value = root
                for _ in range(7):
                    value = value**2 % n
                assert value == pow(3, (n-1)//2, n)
                assert not prime or value == n-1
                assert value != n-1 or flags[k]
                if flags[k]:
                    choices.append((prime, n))
                positions += 1
                primes += prime
                marks += flags[k]
            has_prime = any(prime for prime, _ in choices)
            has_false = any(not prime for prime, _ in choices)
            assert (located is not None) == bool(choices)
            if choices:
                assert offset+step*(a+located*b) == choices[0][1]
            hits += has_prime
            contaminated += has_false
            mixed += has_prime and has_false
            if selected is None and choices:
                # Adversarial selection in a mixed line picks a composite.
                selected = min(choices)
        if selected is not None:
            prime, n = selected
            passed = verify(n, (q,), rng.randrange(1, n))
            assert not passed or prime
            successes += passed
    print("q, positions, prime occurrences, mark occurrences", q, positions, primes, marks)
    print("Lines with primes, with false marks, with both, certified outputs",
          hits, contaminated, mixed, successes)
    assert hits > mixed and contaminated >= mixed and successes
    return mixed


def specialization():
    """Compare rational predictions in a progression with their fixed integer tests."""
    tests = skipped = hits = 0
    for step in (24, 48, 120):
        for offset in (17, 41):
            for a in range(1, 257):
                n = offset+step*a
                if not fmpz(n).is_prime():
                    continue
                for b in range(1, 33):
                    # x=(A^2+b)/(A-b), with the same b before seeing A.
                    u, v = offset**2+b*step**2, -step*(offset+b*step)
                    if gcd(a-b, n) != 1:
                        assert v % n == 0
                        skipped += 1
                        continue
                    x = (a*a+b)*pow(a-b, -1, n) % n
                    assert (x*v-u) % n == 0
                    assert (pow(x, 4, n) == n-1) == ((u**4+v**4) % n == 0)
                    hits += pow(x, 4, n) == n-1
                    tests += 1
    assert hits and skipped
    print("Specialized formulas, skipped divisions, hits", tests, skipped, hits)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.prec = 192
    ctx.threads = 1
    bounds()
    exhaustive()
    assert locate([1]*127) is None and locate([1]*127+[0]*128+[1]) == 255
    scaled_lines(1009, 28)
    assert scaled_lines(2357, 31) > 0
    specialization()
