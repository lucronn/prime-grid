"""Integer bounds and small exact checks for the cyclotomic norm arguments."""

from itertools import product
from math import gcd, prod

from flint import ctx, fmpz, fmpz_mat, fmpz_poly


PRIZE_BITS = 332_200_000
RECORD_EXPONENT = 136_279_841
REAL_LOG_DEGREE = 11_350_000
PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
X = fmpz_poly([0, 1])


def conductor_bound():
    assert 10**100_001 < 2**332_200
    assert PRIMES == tuple(p for p in range(2, 38) if fmpz(p).is_prime())
    # If the first available prime is at least 37, the totient already
    # exceeds the Frobenius bound. Bertrand extends this to all larger primes.
    minimum = prod(p - 1 for p in PRIMES if 5 <= p < 37)
    assert minimum == 15_328_051_200 and 4*minimum > 38*PRIZE_BITS
    bounds = []
    for ell in PRIMES[2:-1]:
        power = (ell**48).bit_length() - 1 - 48
        assert 2**(power+48) < ell**48
        bounds.append(48*(ell+1)*PRIZE_BITS // power)
    degree = max(bounds)
    assert degree == 2_699_784_126
    assert prod(p-1 for p in PRIMES[:11]) > degree
    largest = degree * prod(PRIMES[:10]) // prod(p-1 for p in PRIMES[:10])
    assert largest == 17_092_950_879 and largest < 2**34
    print("Totient and conductor upper bounds", degree, largest)


def frobenius_checks():
    count = primes = zero = 0
    for m in range(3, 37):
        phi = fmpz_poly.cyclotomic(m)
        ell = next(p for p in PRIMES[2:] if m % p)
        for a, b, c in product((-1, 0, 1), repeat=3):
            f = fmpz_poly([a, b, c, 1])
            norm = abs(int(phi.resultant(f)))
            if norm == 0:
                continue

            def conjugate(k):
                return sum(f[j] * X**((j*k) % m) for j in range(4)) % phi

            z = (f**ell * conjugate(-ell) - conjugate(-1)**ell * conjugate(ell)) % phi
            assert all(u % ell == 0 for u in z.coeffs())
            if gcd(m, norm) == 1 and fmpz(norm).is_prime():
                assert z and norm % m == 1
                primes += 1
            if not z:
                zero += 1
                continue
            value = abs(int(phi.resultant(z)))
            assert value % ell**phi.degree() == 0
            assert ell**phi.degree() <= value <= 2**phi.degree() * norm**(ell+1)
            count += 1
    assert min(count, primes, zero) > 0
    print("Nonzero differences, prime inputs, zero differences", count, primes, zero)


def ideal_checks():
    # For an active prime, the two substitutions r and r^-1 have distinct
    # kernels. Products over different candidates use distinct rational primes.
    cases = hits = 0
    for m in (4, 6, 8, 10):
        order = 1 << m
        for h in range(1, order, 42):
            n = 1 + order*h
            r = pow(3, h, n)
            norm = gcd(n, pow(r, order//2, n)+1)
            prime = bool(fmpz(n).is_prime())
            assert norm == (n if prime else 1)
            if prime:
                assert r != pow(r, -1, n) and n % 7
                hits += 1
            cases += 1
    m = 332_192_816
    assert (m + 3225) * 2**26 < 2**55
    assert m - 1 - 55 - 3 == 332_192_757
    assert 0 < hits < cases
    print("Ideal substitutions, distinct conjugate pairs", cases, hits)


def vandermonde_checks():
    # The two blocks of roots are those of f and of the characteristic
    # polynomial of the companion matrix raised to the auxiliary prime.
    for f in (X**2-X-1, X**3-X-1, X**4-X**3-X**2-X+1):
        n = f.degree()
        assert len(f.factor()[1]) == 1
        ell = next(p for p in range(4*n*n+1, 8*n*n) if fmpz(p).is_prime())
        companion = fmpz_mat([[(i == j+1) if j < n-1 else -f[i]
                                for j in range(n)] for i in range(n)])
        assert companion.charpoly() == f
        g = (companion**ell).charpoly()
        resultant = abs(int(f.resultant(g)))
        assert resultant and resultant % ell**n == 0
        combined = f*g
        discr = abs(int(combined.resultant(combined.derivative())))
        expected = abs(f.resultant(f.derivative()) * g.resultant(g.derivative()))
        assert discr == expected * resultant**2 and discr >= ell**(2*n)
    print("Vandermonde controls passed at degrees 2, 3 and 4")


def real_checks():
    # 1 + sum_{j=1}^{(p-1)/2} (z^j + z^-j) vanishes at primitive p-th roots.
    cases = primes = 0
    for p in (5, 7, 11, 13, 17, 19, 23):
        phi = fmpz_poly.cyclotomic(p)
        previous, current = fmpz_poly([2]), X
        real = fmpz_poly([1])
        for _ in range((p-1)//2):
            real += current
            previous, current = current, X*current-previous
        for a, b, c in product(range(-2, 3), range(-2, 3), (1, 2)):
            g = fmpz_poly([a, b, c])
            lifted = fmpz_poly([c, b, a+2*c, b, c])
            norm = abs(int(real.resultant(g)))
            assert phi.resultant(lifted) == norm**2
            if fmpz(norm).is_prime() and norm != p:
                assert norm % p in (1, p-1)
                primes += 1
            cases += 1
    assert primes
    print("Real norms and unramified prime examples", cases, primes)

    # Compare exponents only. No array has size comparable to the conductor.
    s = RECORD_EXPONENT
    k = REAL_LOG_DEGREE + 1
    assert s + 1 < 2**28
    assert 3*40 + 41*2**40 < 2**47
    assert 47 + 12*k + 28 == 136_200_087 <= s - 3
    assert s - 7 - 2*k == 113_579_832
    assert 2*PRIZE_BITS < 2**30 and 30 < s - 7 - 2*k
    print("Real generator degree covered through 2^", REAL_LOG_DEGREE)


if __name__ == "__main__":
    ctx.threads = 1
    conductor_bound()
    frobenius_checks()
    ideal_checks()
    vandermonde_checks()
    real_checks()
