"""The class number heat sum, completed square blocks and partial-product checks."""

from itertools import combinations
from math import ceil, erfc, exp, fsum, gcd, isqrt, log2, pi, prod, sqrt
from time import process_time

from flint import arb, ctx, fmpz
from proth_cm58ideal import reduced


def weight(x):
    return exp(-pi*x*x)/(pi*x) + erfc(sqrt(pi)*x)


def heat(n):
    modulus = fmpz(3*n)
    t = sqrt(3*n)
    stop = ceil(5*t)
    total = fsum(int(fmpz(j).jacobi(modulus))*weight(j/t) for j in range(1, stop+1))
    return stop, total


def compressed(n, primes):
    return 2*pi*sqrt(3*n)/27*prod(1+int(fmpz(-3*n).jacobi(p))/p for p in primes)


def subsets(primes):
    for size in range(len(primes)+1):
        yield from combinations(primes, size)


def direct_block(n, primes):
    """Read the square classes directly, up to the same cutoff as the full sum."""
    t = sqrt(3*n)
    stop = ceil(5*t)
    terms = []
    for subset in subsets((2, *primes)):
        a = prod(subset)
        sign = int(fmpz(a).jacobi(3*n))
        for m in range(1, isqrt(stop//a)+1):
            if gcd(m, 3*n) == 1:
                terms.append(sign*weight(a*m*m/t))
    return fsum(terms)


def controls():
    samples = primes = comparisons = skipped = 0
    worst = largest = 0.
    for s in range(2, 127, 2):
        if s % 3 == 0:
            continue
        n = 1+58*s*s
        if any(e > 1 for _, e in fmpz(n).factor()):
            skipped += 1
            continue
        actual, _ = reduced(n)
        prime = bool(fmpz(n).is_prime())
        _, estimate = heat(n)
        assert round(estimate) == actual and (actual % 4 == 2) == prime
        samples += 1
        largest = max(largest, abs(actual-estimate))
        if not prime:
            continue
        primes += 1
        for ps in subsets((5, 7, 11, 13)):
            bound = (prod(ps)/sqrt(3*n))**1.5
            error = abs(direct_block(n, ps)-compressed(n, ps))
            worst = max(worst, error/bound)
            assert error < (1 << 11)*bound
            comparisons += 1
    print("Full squarefree checks, primes, repeated skipped, largest error",
          samples, primes, skipped, largest)
    print("Compressed blocks and largest normalized error", comparisons, worst)


def timing():
    for u in (5, 7, 9, 11, 13):
        n = 1+(58 << (2*u))
        before = process_time()
        stop, observed = heat(n)
        elapsed = process_time()-before
        prime = bool(fmpz(n).is_prime())
        before = process_time()
        for _ in range(2000):
            check = pow(3, (n-1)//2, n) == n-1
        proof = (process_time()-before)/2000
        assert check == prime
        if all(e == 1 for _, e in fmpz(n).factor()):
            assert abs(round(observed)-observed) < 1e-6
            assert (round(observed) % 4 == 2) == prime
        print("u, n, terms, heat seconds, Proth seconds", u, n, stop, elapsed, proof)


def scale():
    """Count the core primes by an odd-only sieve, and verify the error constants."""
    eligible = bytearray([1])*(1 << 23)
    eligible[0] = 0
    for p in range(3, 4096, 2):
        if eligible[p//2]:
            first = p*p//2
            eligible[first::p] = bytes(1+(len(eligible)-1-first)//p)
    count = sum(eligible)-1  # remove 3
    width = (fmpz.primorial_ui(1 << 24)//6).bit_length()
    lower = 166_096_403+log2(3073)+log2(174)/2
    print("k, denominator bits, log2 T lower proxy", count, width, lower)
    assert 11+1.5*(width-166_096_418) < -212_000_000
    with ctx.workprec(96):
        masses = [arb(1)]
        for j in range(3):
            masses.append(masses[-1]*(4*j+3)/4)
        def norm(row):
            return sum(abs(c)*m for c, m in zip(row, masses, strict=True))
        first = norm((240, -768, 256, 0))
        second = norm((-360, 2160, -1664, 256))
        assert first == 1152 and second == 5088
        assert first+4*second/5 < 5223
        assert 5223*28*(1+2*arb(2).sqrt())*3/1440 < 2**11
        for u, offset, k, bits in [(89, 18_832_951, 14, 74), (162, 49_032_883, 25, 82)]:
            denom = prod([2*j+1 for j in range(2, 60) if eligible[j]][:k])
            t = arb(174).sqrt()*((3073+6*offset) << u)
            assert 2**(11+bits)*(denom/t)**arb("1.5") < 1


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    controls()
    timing()
    scale()
    print("Internal CPU", process_time()-start)
