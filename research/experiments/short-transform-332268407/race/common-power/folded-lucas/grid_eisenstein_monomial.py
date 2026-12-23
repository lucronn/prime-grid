"""A common base-two test with four Eisenstein orientations per prime pair."""
from collections import Counter
from itertools import combinations
from math import ceil, comb, expm1, gcd, isqrt, lcm, log, log1p, log2, prod
from time import process_time

from flint import arb, ctx, fmpz

from grid_eisenstein_slice import prime_range
from grid_eisenstein_word import multiply as ring_product, norm, primary_gcd

B = 65_536
M = 104_556_567
YEAR = 365 * 86_400


def cubic_deficit(base, n):
    """For a prime n, how many factors of three can be removed from n-1?"""
    exponent = n-1
    depth = 0
    while exponent % 3 == 0 and pow(base, exponent//3, n) == 1:
        exponent //= 3
        depth += 1
    return depth


def original_grid():
    counts = Counter()
    for p in prime_range(5, 399):
        for j in range(1, min(p, 80)+1):
            n = 1 + 4**j * 3**p
            if not fmpz(n).is_prime():
                continue
            a, b = cubic_deficit(2, n), cubic_deficit(3, n)
            assert a >= 1
            v = 0
            k = j
            while k % 3 == 0:
                k //= 3
                v += 1
            assert b == min(p, a+v)
            counts[a] += 1
    print("Prime cases by base-2 deficit", dict(sorted(counts.items())))
    n = 1 + 4**3 * 3**31
    assert fmpz(n).is_prime() and (cubic_deficit(2, n), cubic_deficit(3, n)) == (2, 3)
    # A single lost factor of three already misses this prime on a full row.
    modulus = prod(1+4**j*3**31 for j in range(1, 9))
    y = pow(2, 4**8 * 3**31, modulus)
    for lost, expected in ((1, 1), (2, n)):
        x = pow(2, 4**8 * 3**(30-lost), modulus)
        assert gcd(y-1, modulus)//gcd(x-1, modulus) == expected


def direct_representations(d):
    """All positive odd a,b with a²+3b²=4d, for small d."""
    for b in range(1, isqrt(4*d//3)+1, 2):
        a = isqrt(4*d-3*b*b)
        if a % 2 and a*a + 3*b*b == 4*d:
            yield a, b


def multiply(pair, other):
    a, b = pair
    c, d = other
    return (a*c-3*b*d)//2, (a*d+b*c)//2


def four(r, s):
    """Generate the four positions without scanning all b up to 2 sqrt(rs)."""
    u = next(direct_representations(r))
    c, d = next(direct_representations(s))
    found = set()
    for sign in (-1, 1):
        z = multiply(u, (c, sign*d))
        for _ in range(3):
            a, b = map(abs, z)
            if a % 2:
                assert b % 2 and a*a + 3*b*b == 4*r*s
                assert gcd(a, 6*r*s) == 1
                found.add((a, b))
            z = multiply(z, (-1, 1))
    assert len(found) == 4
    return [(a, b, r*s) for a, b in sorted(found)]


def verify(positions, A, m):
    """Reduced batch only. Check both signed individual powers and the shared gcd."""
    U = 3**m
    Z = U*A*A
    assert gcd(A, 6) == 1 and U > 4*A**4+1
    labels = []
    oriented = (1, 0)
    expected = 1
    hits = 0
    signs = Counter()
    for a, b, d in positions:
        assert not A % a and not A % d
        n = 1 + Z*(Z+1)*a*a//d
        sign = 1 if (a+b) % 4 == 0 else -1
        signed_b = sign*b
        v = Z*a//d
        pi = (1 + v*((a-signed_b)//2), -v*signed_b)
        assert norm(pi) == n and (pi[0] % 2, pi[1] % 2) == (0, 1)
        oriented = ring_product(oriented, pi)
        assert 4*n*d == a*a*(1+2*Z)**2 + 3*b*b
        assert (n-1) % (U*A) == 0
        prime = bool(fmpz(n).is_prime())
        y = pow(2, (n-1)//3, n)
        signed = (b*(2*y+1) + sign*a*(1+2*Z)) % n == 0
        assert ((y*y+y+1) % n == 0) == prime
        assert (gcd(n, b) == 1 and signed) == prime
        if prime:
            signs[sign] += 1
            expected *= n
            hits += 1
        labels.append(n)
    assert len(labels) == len(set(labels))
    modulus = prod(labels)
    x = pow(fmpz(2), A*A*Z*(Z+1)//3, fmpz(modulus))
    v = pow(fmpz(2), A**4 * 3**(m-1), fmpz(modulus))
    assert x == (v*pow(v, Z, fmpz(modulus))) % modulus
    result = gcd(modulus, int(x*x+x+1))
    assert result == expected
    # The primary gcd with the rational result must also divide X-omega.
    c, d = primary_gcd(oriented, result)
    assert norm((c, d)) == result
    quotient = ring_product((int(x), -1), (c-d, -d))
    assert all(v % result == 0 for v in quotient)
    assert (c % 2, d % 2) == [(1, 0), (0, 1), (1, 1)][hits % 3]
    return hits, signs


def controls():
    small = [q for q in prime_range(7, 43) if q % 3 == 1]
    families = []
    for r, s in combinations(small, 2):
        positions = four(r, s)
        assert {(a, b) for a, b, _ in positions} == set(direct_representations(r*s))
        families.append(positions)
    # Include distinct norms and proper subsets, with the same common exponent.
    families.append(families[0]+families[1]+families[2])
    signs = Counter()
    total = batches = multiple = 0
    for positions in families:
        A = lcm(*(a*d for a, _, d in positions))
        m = ceil((4*log2(A)+3)/log2(3))
        for i in range(8):
            subset = positions if i % 2 == 0 else positions[1:]
            count, found = verify(subset, A, m+i)
            signs.update(found)
            total += len(subset)
            batches += 1
            multiple += count > 1
    assert signs[1] and signs[-1]
    print("Batches, labels, hits by sign, multiple hits", batches, total, signs, multiple)


def prime_power(q, bound):
    power = q
    while power*q <= bound:
        power *= q
    return power


def parameters():
    """Pair rows use combinations(split, 2), then four(r, s) in increasing a."""
    primes = prime_range(2, 2*B)
    split = [q for q in primes if q <= B and q % 3 == 1]
    A = prod(prime_power(q, 2*B) for q in primes if q >= 5)
    return split, A


def full_grid():
    split, A = parameters()
    primes = [n for n in range(2, 2*B+1) if fmpz(n).is_prime()]
    assert split == [q for q in primes if q <= B and q % 3 == 1]
    check = [n for n in range(5, 2*B, 2) if n % 3]
    while len(check) > 1:
        check = [lcm(*check[i:i+2]) for i in range(0, len(check), 2)]
    assert check == [A]
    count = 4*comb(len(split), 2)
    assert count == 21_235_644
    print("Split primes, positions, A bits", len(split), count, A.bit_length())
    print("Last pair and its positions", split[-2:], four(*split[-2:]))
    # Z²/B² < N < 9 Z². Validate the chosen m with interval logarithms.
    m = ceil((99_999_999*log2(10)+2*log2(B)-4*log2(A))/(2*log2(3)))
    assert m == M
    assert (m-1)*log2(3) > 4*A.bit_length()+3
    with ctx.workprec(128):
        log_z = m*arb(3).log() + 2*arb(A).log()
        low = 2*(log_z-arb(B).log())
        high = 2*log_z + arb(9).log()
        decimal = arb(10).log()
        assert low/decimal > 99_999_999
        assert high/decimal < 100_000_010
        print("m, endpoint log10 bounds", m, low/decimal, high/decimal)
        print("Upper bound for log2 common exponent", (2*log_z+2*arb(A).log())/arb(2).log())
        survival = prod(1-1/q for q in primes)
        for size in (low, high):
            probability = 1/(float(size)*survival)
            half = ceil(-log(2)/log1p(-probability))
            print("Model chance, tests for half, seconds/test",
                  -expm1(count*log1p(-probability)), half, YEAR/half)
        lower = -2*expm1(count*log1p(-3*probability*(1-probability))/2)/3
        print("Model probability lower bound for nonzero ternary count", lower)
        bits = 332_192_806
        assert low/arb(2).log() > bits
    # Signed angles give a single bound on all repeated prime factors.
    bound = 2*B*B
    assert bound == 2**33 and (2*B)**2 > bound
    with ctx.workprec(128):
        assert 2*arb.pi()/arb(3).sqrt() < arb(363)/100
    max_loss = (363*B*B * (2*33) + 99)//100
    print("Maximum shared bit loss", max_loss)
    for k in (half, count):
        lower = k*bits - max_loss
        print("LCM subset, lower bound bits, TB, write-only years",
              k, lower, lower/8e12, lower*(bits-2)/(8*320e9*YEAR))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the replay")
    ctx.threads = 1
    start = process_time()
    original_grid()
    controls()
    full_grid()
    print("CPU seconds", process_time()-start)
