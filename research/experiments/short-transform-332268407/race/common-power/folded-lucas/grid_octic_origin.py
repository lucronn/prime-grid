"""Independent residue and prime checks for the all-positive grid orbit."""
from collections import Counter, defaultdict
from time import process_time

from flint import ctx, fmpz, nmod_mat
import numpy as np

from grid_record_ternary_alignment import ALIGNED
from grid_strip_holdout import small_primes


def direct(primes):
    """Iterate G modulo every odd prime to its first projective return."""
    p = np.array(primes, np.int64)
    x, y, z = 0*p+2, 0*p+1, 0*p+1
    periods = {}
    blocked = defaultdict(list)
    d = 0
    while len(p):
        hits = (x*x+3*y*y) % p == 0
        for prime in p[hits]:
            blocked[int(prime)].append(d)
        x, y, z = 2*z % p, (x-y) % p, (x+3*y) % p
        d += 1
        done = (x == 2*y % p) & (y == z)
        if done.any():
            for prime in p[done]:
                periods[int(prime)] = d
            x, y, z, p = (row[~done] for row in (x, y, z, p))
        assert d <= 65536
    return periods, blocked


def ring(a, b, p):
    """Multiplication by a+b sqrt(-7), also valid in the split case."""
    return nmod_mat([[a, -7*b], [b, a]], p)


def orbit(p):
    """Compute the period and the number of hits by the two trace equations."""
    one = ring(1, 0, p)
    half = (p+1)//2
    if p == 7:
        return 7, 4, False
    size = p-(1 if p % 7 in (1, 2, 4) else -1)
    ratio = ring(-3*pow(4, -1, p), pow(4, -1, p), p)
    period = size
    assert ratio**period == one
    for prime, multiplicity in fmpz(size).factor():
        for _ in range(multiplicity):
            if ratio**(period//int(prime)) != one:
                break
            period //= int(prime)
    if p % 24 not in (1, 7):
        return period, 0, False

    t = int(fmpz(2).sqrtmod(p))
    s = int(fmpz(-3).sqrtmod(p))
    inverse = pow(2*t, -1, p)
    u = ring(inverse, inverse, p)
    assert u**2 == ratio
    classes = 0
    for sign in (-1, 1):
        target = ring((7*sign-3*t)*half, s*(t-sign)*half, p)
        assert target.det() == 1
        if (target*u.inv())**period == one:
            classes += 2
    assert (size//2) % period == 0
    assert p % 48 in (1, 7) or not classes
    maximal = period == size//2 and p % 48 in (1, 7)
    assert not maximal or classes == 4
    return period, classes, maximal


def projective_value(depth, modulus):
    """N/A^4 at a depth known to give zero modulo the underlying prime."""
    matrix = nmod_mat([[1, -2], [1, 0]], modulus)**depth
    b = int(matrix[0, 0])+int(matrix[0, 1])
    a = int(matrix[1, 0])+int(matrix[1, 1])
    t = b*pow(a, -1, modulus) % modulus
    return (t**4+2*t*t+4) % modulus


def check_lifts(p, period, hits):
    power = nmod_mat([[1, -2], [1, 0]], p*p)**period
    assert int(power[1, 0]) % p == 0 and power[1, 0] != 0
    for start in hits:
        d, stride, q = start, period, p
        for _ in range(2):
            now = projective_value(d, p*q)
            step = projective_value(d+stride, p*q)-now
            assert now % q == step % q == 0
            digit = -(now//q)*pow(step//q, -1, p) % p
            d += digit*stride
            stride *= p
            q *= p
            assert projective_value(d, q) == 0


def check_primes():
    primes = [p for p in small_primes(65535) if p > 2]
    periods, blocked = direct(primes)
    assert len(periods) == len(primes) == 6541
    assert blocked[7] == [0, 1, 3, 4]
    counts = Counter()
    allowed = Counter()
    maximal = 0
    for p in primes:
        period, predicted, full = orbit(p)
        hits = blocked[p]
        assert (period, predicted) == (periods[p], len(hits))
        assert all((-d-3) % period in hits for d in hits)
        assert (ALIGNED+12) % period not in hits
        check_lifts(p, period, hits)
        counts[predicted] += 1
        if p > 7 and p % 48 in (1, 7):
            allowed[predicted] += 1
            maximal += full
    print("Primes, slots, blocked classes", len(primes), sum(periods.values()),
          sum(map(len, blocked.values())))
    print("All primes, allowed above seven, maximal", counts, allowed, maximal)
    assert counts == {0: 5934, 2: 121, 4: 486}
    assert allowed == {0: 206, 2: 121, 4: 485} and maximal == 452


def check_integers():
    values = [0, 1]
    for _ in range(256):
        values.append(values[-1]-2*values[-2])
    x, y, z = 2, 1, 1
    primes, passes = [], []
    for d in range(128):
        a, b = values[d+1:d+3]
        n = x*x+3*y*y
        assert (x, y, z) == (a*a+b*b, a*a, (b-a)**2+a*a)
        assert b*b-a*b+2*a*a == 1 << (d+1)
        assert b*b-2*a*a == values[2*d+3]
        assert n*values[2*d+3] == b**6-8*a**6
        assert n == (1 << (2*d+3))-z*z and n % 24 == 7
        if d == 12:
            assert n == 68591527 and (x, y, z) == (8282, 1, 8101)
        w = b*b*pow(2*a*a, -1, n) % n
        assert (w*w+w+1) % n == 0
        c = (1, 1, 2, 0)[d % 4]
        if pow(2, (n-1)//3, n) == pow(w, c, n):
            passes.append(d)
        if fmpz(n).is_prime():
            primes.append(d)
            assert pow(2, (n-1)//6, n) == pow(w, 2*c, n)
        x, y, z = 2*z, x-y, x+3*y
    assert passes == primes == [0, 1, 2, 5, 6, 9, 12, 16, 51, 68, 83, 90, 117]
    print("Depths passing the cubic test and independently prime", primes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions")
    ctx.threads = 1
    start = process_time()
    check_integers()
    check_primes()
    print("CPU seconds", round(process_time()-start, 3))
