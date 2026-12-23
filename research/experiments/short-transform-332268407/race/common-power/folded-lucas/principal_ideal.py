"""Small exact controls for the ideal-relation and class polynomial bounds."""

from math import gcd, isqrt, prod

from flint import ctx, fmpz, fmpz_mat, fmpz_poly


RECORD_BITS = 136_279_841
X = fmpz_poly([0, 1])


def prime_divisors(n):
    return [int(p) for p, _ in fmpz(n).factor()]


def totient(n):
    return prod(int(p)**(int(a)-1) * (int(p)-1) for p, a in fmpz(n).factor())


def bounds():
    # After 2, 3, 5 the j-th prime is >= 15j/4. Check a full period
    # of the integers > 1 prime to 30, starting at 7.
    residues = [i for i in range(2, 32) if gcd(i, 30) == 1]
    assert len(residues) == 8
    assert all(4*r >= 15*j for j, r in enumerate(residues, 1))
    count = 6_000_000
    assert (15*count//12)**4 > 2**91
    assert 91*count > 4*RECORD_BITS
    omega_bound = count + 2
    weight = RECORD_BITS - 3 - omega_bound
    assert weight == 130_279_836
    assert 10**100_001 < 2**332_200 and 332_200_000 < 2**29
    assert weight - 29 == 130_279_807
    print("Upper bound on distinct primes in P-1", omega_bound)
    print("Lower bound exponents for split weight and class order", weight, weight-29)

    # 10^99,999,999 > 2^332,192,804 via a smaller comparison raised
    # to the thousandth power. sqrt(163) < 16 costs at most three bits.
    assert 4*10**100_000 > 7*2**332_192 and 7**1000 > 10*2**2804
    conductor_bits = 332_192_804//4 - 3
    assert 163 < 16**2 and conductor_bits == 83_048_198
    assert 3*(1+conductor_bits) < 2**28
    assert conductor_bits - 28 == 83_048_170
    print("Ring class degree lower bound exponent", conductor_bits-28)


def difference_operator(n):
    # Coordinates are exponents of a fixed generator of C_n.
    row = [1] + [0]*(n-1)
    primes = prime_divisors(n)
    for ell in primes:
        step = n//ell
        row = [row[j] - row[j-step] for j in range(n)]
    assert set(row) <= {-1, 0, 1}
    assert row.count(1) == row.count(-1) == 2**(len(primes)-1)
    assert all(row[j] == -row[j-n//2] for j in range(n))
    return row


def kernel_controls():
    # The lattice spanned by prime-order subgroup cosets is saturated
    # exactly when every nonzero Smith invariant is one.
    tested = 0
    for n in range(2, 65, 2):
        row = difference_operator(n)
        matrix = fmpz_mat([[row[i-j] for j in range(n)] for i in range(n)])
        cosets = []
        for ell in prime_divisors(n):
            step = n//ell
            for k in range(step):
                cosets.append([int(j % step == k) for j in range(n)])
        lifts = fmpz_mat(cosets)
        assert matrix.rank() == totient(n)
        assert lifts.rank() == n - totient(n)
        assert matrix * lifts.transpose() == fmpz_mat(n, len(cosets))
        smith = lifts.snf()
        assert all(smith[i, i] == 1 for i in range(n-totient(n)))
        tested += 1
    print("Integral kernels checked", tested)


def split_controls():
    # Start with 2-zeta_p. Its conjugates have disjoint support since
    # 2 has order p at every prime dividing 2^p-1.
    checks = factors = 0
    for p in (5, 11, 13, 17, 19, 23, 31, 43, 61):
        n = p - 1
        row = difference_operator(n)
        generator = next(g for g in range(2, p)
                         if all(pow(g, n//ell, p) != 1 for ell in prime_divisors(n)))
        phi = fmpz_poly.cyclotomic(p)
        norm = 2**p - 1
        for q in prime_divisors(norm):
            assert q % p == 1 and len({pow(2, k, q) for k in range(p)}) == p
            factors += 1

        def numerator(scale):
            result = fmpz_poly([1])
            for j, sign in enumerate(row):
                if sign == 1:
                    power = (scale * pow(generator, j, p)) % p
                    result = result * (2-X**power) % phi
            return result

        top, bottom = numerator(1), numerator(-1)
        denominator_norm = norm**row.count(-1)
        assert phi.resultant(top) == phi.resultant(bottom) == denominator_norm
        assert gcd(7, denominator_norm) == 1
        z = (top**7 * numerator(-7) - bottom**7 * numerator(7)) % phi
        assert z and all(c % 7 == 0 for c in z.coeffs())
        value = abs(int(phi.resultant(z)))
        assert value % 7**n == 0 and 7**n <= value <= 2**n * denominator_norm**8
        checks += 1
    print("Split products and rational prime divisors", checks, factors)


def reduced_forms(d):
    """Primitive reduced positive forms of discriminant -d."""
    count = 0
    for a in range(1, isqrt(d//3)+1):
        for b in range(-a, a+1):
            c, rem = divmod(b*b + d, 4*a)
            if rem or a > c or gcd(a, b, c) != 1:
                continue
            if b < 0 and (abs(b) == a or a == c):
                continue
            count += 1
    return count


def character(d, p):
    if p == 2:
        return 0 if d % 2 == 0 else (1 if -d % 8 == 1 else -1)
    return int(fmpz(-d).jacobi(p))


def ring_controls():
    count = 0
    for d in (3, 4, 7, 8, 11, 19, 43, 67, 163):
        assert reduced_forms(d) == 1
        unit_index = {3: 3, 4: 2}.get(d, 1)
        for f in range(2, 25):
            primes = prime_divisors(f)
            numerator = f * prod(p-character(d, p) for p in primes)
            h = reduced_forms(d*f*f)
            assert h * unit_index * prod(primes) == numerator
            assert 3*h >= totient(f)
            assert totient(f) * (len(primes)+1) >= f
            count += 1
    print("Ring class numbers checked by reduced forms", count)


if __name__ == "__main__":
    ctx.threads = 1
    bounds()
    kernel_controls()
    split_controls()
    ring_controls()
