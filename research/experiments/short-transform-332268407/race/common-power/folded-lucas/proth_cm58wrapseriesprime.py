"""Exact local controls and a four-prime exception for truncated return series."""

from fractions import Fraction
from math import comb, gcd
from time import process_time

from flint import ctx, fmpz


def pass_counts(p, limit):
    """Count zeros of S_m-1 among nonzero squares modulo p."""
    half = (p-1)//2
    coefficients = [(-1)**j*comb(half, j) % p for j in range(half+1)]+[0]*half
    xs = [(1-t*t) % p for t in range(1, half+1)]
    powers = [1]*half
    values = [0]*half
    counts = [0]
    for j in range(limit):
        k, c = j, 1
        while k and c:
            k, digit = divmod(k, p)
            c = c*coefficients[digit] % p
        for i, x in enumerate(xs):
            values[i] = (values[i]+c*powers[i]) % p
            powers[i] = powers[i]*x % p
        counts.append(values.count(1))
    return counts


def local_controls():
    checks = exceptions = 0
    for p in (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43):
        half = (p-1)//2
        counts = pass_counts(p, p*p-1)
        for m in range(2, p*p):
            if m % p == 0:
                continue
            expected = half < m < p or m == half*p+1 or 2*m > p*p
            assert (counts[m] == half) == expected
            if m % 2:
                both = expected and counts[(m+1)//2] == half
                assert both == (m == p*p-p+1)
                exceptions += both
            if m <= half:
                assert counts[m] <= min(m-1, half-m+1)
            checks += 1
    print("Local cutoffs, simultaneous exceptions", checks, exceptions)


def semiprimes():
    primes = [p for p in range(5, 300) if fmpz(p).is_prime() and fmpz(-58).jacobi(p) == 1]
    counts = {p: pass_counts(p, primes[-1]) for p in primes}
    maximum = [Fraction(0), Fraction(0)]
    examples = 0
    for i, p in enumerate(primes):
        for q in primes[i+1:]:
            total = (p-1)*(q-1)//4
            full = Fraction(counts[p][q]*counts[q][p], total)
            half = Fraction(counts[p][(q+1)//2]*counts[q][(p+1)//2], total)
            assert full <= (Fraction(2, 3) if q < 2*p else Fraction(1, 2))
            assert half <= Fraction(1, 2)
            maximum[0] = max(maximum[0], full)
            maximum[1] = max(maximum[1], half)
            examples += 1
    print("Split semiprimes, maximum full and half probabilities", examples, *maximum)


def literal(n, t):
    """Integer central binomials, with the two truncations and their boundary."""
    half = (n-1)//2
    step = (1+58*t*t)*pow(4, -1, n) % n
    c = power = 1
    total = 0
    for j in range(n):
        term = c*power % n
        total = (total+term) % n
        if j == half:
            mid, delta = total, term
        c = c*(4*j+2)//(j+1)
        power = power*step % n
    return total, mid, delta


def short_sum(p, h, t):
    step = (1+58*t*t)*pow(4, -1, p) % p
    return sum(comb(2*j, j)*pow(step, j, p) for j in range(h)) % p


def literal_controls():
    checked = 0
    for w in (4, 8):
        n = 1+58*w*w
        primes = [int(p) for p, _ in fmpz(n).factor()]
        results = {}
        for t in (*range(1, 12), 13, 3*w, 5*w):
            assert gcd(t, n) == 1
            full, mid, delta = literal(n, t)
            for p in primes:
                assert full % p == short_sum(p, n//p, t)
                assert mid % p == short_sum(p, (n//p+1)//2, t)
                checked += 2
            results[t] = delta
        test = gcd(results[3*w], n) == 1 and (results[5*w]+results[3*w]) % n == 0
        assert test == bool(fmpz(n).is_prime())
    print("Direct integer-series checks", checked)


def lifting_controls():
    p = 31
    n = p*p
    central = 1
    coefficients = []
    for j in range(n):
        coefficients.append(central % n)
        central = central*(4*j+2)//(j+1)
    for cutoff in ((n+1)//2, n):
        roots = []
        for t in range(1, n):
            if t % p == 0:
                continue
            step = (1+58*t*t)*pow(4, -1, n) % n
            value = 0
            for j in range(cutoff-1, -1, -1):
                value = (value*step+coefficients[j]) % n
            if value == 1:
                roots.append(t % p)
        assert sorted(roots) == list(range(1, p))
        print("Square modulus, cutoff, unit roots", n, cutoff, len(roots))


def example():
    p = 67_108_879
    v = fmpz(p)**43
    q = int(v.root(7))+139
    r = int(v.root(3))+1+(68_193 << 280)
    s = ((1 << 559)+1)*pow(p*q*r, -1, 1 << 560) % (1 << 560)
    n = p*q*r*s
    assert 2**26 < p < q < r < s
    assert n % 48 == 17 and n.bit_length() == 1118
    assert n % (1 << 560) == 1+(1 << 559)
    assert ((n-1) >> 559) < 2**559
    for prime, k in zip((p, q, r, s), (43, 7, 3, 2), strict=True):
        assert fmpz(prime).is_prime() and fmpz(-58).jacobi(prime) == 1
        assert n < prime**k < 2*n
    m = n//s
    bound = min(m-1, s-m)/(s-1)
    assert bound < 0.381
    print("Example bits, least factor, half bound", n.bit_length(), p, bound)


def egyptian_bound():
    target = 1-Fraction(1, 3_263_442)
    leaves = []
    visited = 0

    def search(total, prefix):
        nonlocal visited
        visited += 1
        if total >= target:
            leaves.append((total, prefix))
            return
        lower = max(prefix[-1] if prefix else 2, 1//(1-total)+1)
        upper = (5-len(prefix))//(target-total)
        for d in range(lower, upper+1):
            search(total+Fraction(1, d), prefix+(d,))

    search(Fraction(0), ())
    assert leaves == [(target, (2, 3, 7, 43, 1807))]
    print("Egyptian prefixes and attainments", visited, leaves)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    local_controls()
    semiprimes()
    literal_controls()
    lifting_controls()
    example()
    egyptian_bound()
    print("CPU seconds", process_time()-start)
