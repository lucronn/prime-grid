"""Exact unitary-divisor parity over affine intervals and a 31-query decoder."""

from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt
from random import Random
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_fareypool import FIRST, LIMIT, SIZE, U, forms, initial, labels
from proth_eta_columns import floor_sum


def lift(d, t, u, first):
    """At t+d*i the cofactor modulo d is affine with invertible linear term."""
    s = first+6*t
    b = 58*pow(4, u, d*d) % (d*d)
    q, rem = divmod(1+b*s*s, d)
    assert not rem
    return -q*pow(12*b*s, -1, d) % d


def progressions(u, first, size, cap):
    """All d>1 unitary-pair contributions. Return (start, step, length) modulo two."""
    for d, k, c in forms(cap):
        low = initial(d, u, first)
        if low >= size:
            continue
        for t in labels(d, k, c, u, first):
            start = low+(t-low) % d
            if start >= size:
                continue
            count = (size-1-start)//d+1
            if count == 1:
                s = first+6*start
                n = (1+58*pow(4, u, d*d)*s*s) % (d*d)
                assert n % d == 0
                if gcd(d, n//d) == 1:
                    yield start, d, 1
                continue
            avoid = lift(d, start, u, first)
            products = [1]
            for p, _ in fmpz(d).factor():
                products += [int(p)*e for e in products]
            for e in products:
                r = avoid % e
                if r < count:
                    yield start+r*d, e*d, (count-1-r)//e+1


def interval(sequence, size, a, b, low, high):
    """XOR of hits in [low, high) after permutation by a*t+b modulo size."""
    answer = 0
    for first, step, count in sequence:
        offset = a*first+b
        if count == 1:
            answer ^= low <= offset % size < high
        else:
            left = floor_sum(count, size, a*step, offset-low)
            right = floor_sum(count, size, a*step, offset-high)
            answer ^= (left-right) % 2
    return answer


def find_one(query, size, a, b):
    """Eight equal buckets. An odd one always permits bisection to a single hit."""
    width = size//8
    calls = 0
    for low in range(0, size, width):
        high = low+width
        calls += 1
        if not query(low, high):
            continue
        while high-low > 1:
            mid = (high+low)//2
            calls += 1
            if query(low, mid):
                high = mid
            else:
                low = mid
        return ((low-b)*pow(a, -1, size)) % size, calls
    return None, calls


def small():
    rng = Random(20261217)
    intervals = wins = 0
    for u, first, size in ((8, 1, 8), (9, 1, 16), (10, 1, 32)):
        assert 29*(first+6*(size-1))**2 < 2 << (2*u)
        values = [1+58*((first+6*i) << u)**2 for i in range(size)]
        truth = [int(fmpz(n).is_prime()) for n in values]
        seq = [(0, 1, size)]+list(progressions(u, first, size, isqrt(values[-1])))
        for _ in range(3):
            a, b = rng.randrange(1, size, 2), rng.randrange(size)
            bits = [0]*size
            for i, value in enumerate(truth):
                bits[(a*i+b) % size] = value

            def query(low, high):
                return interval(seq, size, a, b, low, high)

            for low in range(size):
                for high in range(low+1, size+1):
                    assert query(low, high) == sum(bits[low:high]) % 2
                    intervals += 1
            result, calls = find_one(query, size, a, b)
            assert calls <= 8+size.bit_length()-4
            if result is not None:
                n = values[result]
                assert truth[result] and pow(3, (n-1)//2, n) == n-1
                wins += 1
            else:
                assert all(sum(bits[i:i+size//8]) % 2 == 0 for i in range(0, size, size//8))
        print("u, size, primes and progressions", u, size, sum(truth), len(seq))
    print("Independent interval checks and successful small decodes", intervals, wins)


def moments():
    pair_checks = 0
    for size in (8, 16, 32):
        width = size//8
        for i, j in combinations(range(size), 2):
            close = sum(((a*i+b) % size)//width == ((a*j+b) % size)//width
                        for a in range(1, size, 2) for b in range(size))
            assert 8*close <= size*size//2
            pair_checks += 1
    for h in range(32):
        bound = 0 if h == 0 else 1 if h % 2 else max(0, 1-Fraction(h-1, 8))
        assert (37*h-9*h*(h-1))/64 <= bound

    def lower(lam):
        return (37*lam-9*Fraction(11, 10)*lam**2)/64

    floor = min(lower(Fraction(3, 2)), lower(Fraction(11, 5)))
    assert floor > Fraction(1, 2)
    print("Collision checks, conditional floor, central model bound",
          pair_checks, float(floor), float(lower(Fraction(17882, 10000))))
    budget = 365*86400-2*2_300_000-1000
    print("Time allowance, seconds per parity query", budget, budget/31)
    # A synthetic oracle for target-scale indexing, with hits at the two ends of each bucket.
    a, b = 3_021_373, 41_524_101
    for j in range(8):
        for x in (j*(SIZE//8), (j+1)*(SIZE//8)-1):
            answer, calls = find_one(lambda l, r: l <= x < r, SIZE, a, b)
            assert (a*answer+b) % SIZE == x and calls == 24+j
    print("Target bucket boundary singleton checks", 16)


def target():
    # Only the finite prefix d=2..LIMIT, excluding the known pair d=1.
    seq = list(progressions(U, FIRST, SIZE, LIMIT))
    a, b = 3_021_373, 41_524_101
    whole = interval(seq, SIZE, a, b, 0, SIZE)
    head = interval(seq, SIZE, a, b, 0, SIZE//8)
    print("Partial target progressions, overall parity, first bucket parity", len(seq), whole, head)
    # Independent spot checks via exact division modulo d² on actual labels.
    checks = 0
    for d, k, c in forms(1024):
        for t in labels(d, k, c, U, FIRST):
            r = lift(d, t, U, FIRST)
            for index in (0, r, r+1, (SIZE-1-t)//d):
                s = FIRST+6*(t+index*d)
                n = (1+29*pow(2, 2*U+1, d*d)*s*s) % (d*d)
                assert n % d == 0 and gcd(index-r, d) == gcd(d, n//d)
                checks += 1
    print("Cofactor gcd checks", checks)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    small()
    moments()
    target()
    print("CPU seconds", round(process_time()-start, 4))
