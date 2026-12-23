"""A square-divisor exclusion certificate and an exact two-theta primality test."""

from functools import lru_cache
from math import comb, isqrt
from time import process_time

from flint import fmpz, fmpz_poly, nmod_mat, nmod_poly

from proth_eta import EXPONENT


# One cutoff for each [lo/100,(lo+5)/100], lo=200,205,...,670.
# The rank and height checks below certify the choices independently of their search.
CUTOFFS = (
    14, 14, 14, 14, 14, 14, 25, 27, 27, 32, 32, 32, 32, 41, 44, 43, 43, 45, 60,
    61, 62, 59, 60, 84, 93, 103, 107, 123, 123, 138, 154, 167, 167, 186, 200,
    215, 182, 121, 186, 225, 216, 201, 194, 185, 180, 155, 151, 138, 123, 122,
    123, 106, 95, 87, 86, 77, 74, 64, 62, 61, 61, 43, 32, 32, 32, 32, 37, 39,
    33, 34, 33, 29, 29, 27, 28, 26, 24, 24, 23, 22, 22, 14, 14, 13, 13, 13,
    13, 12, 12, 12, 12, 10, 10, 9, 9,
)
C = (2*(EXPONENT+28)+30)//31
PRECISION = 2*C+2


def monomials(lo, cutoff):
    """Use both ends of the interval for the archimedean weights."""
    return [(i, j) for i in range((cutoff+1)//2) for j in range((cutoff+1)//2)
            if max(i*t+j*(1550-2*t) for t in (lo, lo+5)) < 100*cutoff-1]


def jets(cutoff):
    return [(a, b) for b in range((2*cutoff+30)//31)
            for a in range((2*cutoff-31*b+3)//4)]


@lru_cache(None)
def choose(i, j):
    if i < 0:
        return (-1)**j*comb(j-i-1, j)
    return comb(i, j)


def rank_check(terms, rows, prime, x0, clear):
    """Check full row rank and coprimality after specialization at X=x0."""
    degree = max(j for i, j in terms)
    shift = 2*degree if clear else 0
    trans = sorted({i-2*j+shift for i, j in terms})
    a_values = {a for a, _ in rows}
    b_values = {b for _, b in rows}
    left = {(i, a): choose(i, a) % prime for i in trans for a in a_values}
    right = {(j, b): choose(j, b) % prime for j in range(degree+1) for b in b_values}
    mat = nmod_mat([[left[i-2*j+shift, a]*right[j, b] % prime for i, j in terms]
                    for a, b in rows], prime)
    kernel, dim = mat.nullspace()
    assert dim == len(terms)-len(rows) and dim >= 2
    gcd_poly = nmod_poly([], prime)
    full_degree = False
    shifted = []
    for col in range(dim):
        coeffs = [0]*(degree+1)
        for idx, (i, j) in enumerate(terms):
            coeffs[j] = (coeffs[j]+int(kernel[idx, col])*pow(x0, i, prime)) % prime
        # Some 2J-row minor of the shifted integer lifts must be nonzero.
        for offset in range(degree):
            shifted.append([0]*offset + coeffs + [0]*(degree-1-offset))
        poly = nmod_poly(coeffs, prime)
        full_degree |= poly.degree() == degree
        gcd_poly = gcd_poly.gcd(poly)
    assert full_degree and gcd_poly.degree() == 0 and prime > degree
    assert nmod_mat(shifted, prime).rank() == 2*degree
    return dim


def height_check(terms, rows, lo, cutoff):
    """Bound the integer lifts, determinant norms, and dyadic divisibility margins."""
    i_max = max(i for i, j in terms)
    j_max = max(j for i, j in terms)
    a_max = max(a for a, b in rows)
    r = len(rows)
    # The cleared binomials have upper indices i+2*(j_max-j), j.
    # Negative upper indices in the uncleared variant use (-1)^a binom(a+2j-i-1,a).
    entry_bits = max(i_max+2*j_max, a_max+2*j_max)+j_max
    lift_bits = r*(entry_bits+r.bit_length()) + len(terms).bit_length()
    minor_bits = 2*j_max*(lift_bits+(2*j_max).bit_length())
    assert minor_bits < 2*C
    power_of_two = min(2*C*((max(0, 2*cutoff-31*b)+3)//4)+EXPONENT*b
                       for b in range((2*cutoff+30)//31+1))
    weight = max(i*t+j*(1550-2*t) for t in (lo, lo+5) for i, j in terms)
    margin = power_of_two-lift_bits-(weight*C+99)//100
    assert margin > 0, (lo, margin, lift_bits)
    return lift_bits, minor_bits, margin


def certificate():
    assert len(CUTOFFS) == 95 and 31*C >= 2*(EXPONENT+28) and PRECISION < EXPONENT
    primes = (1_000_003, 1_000_033)
    assert all(fmpz(q).is_prime() for q in primes)
    bounds = []
    sizes = []
    begin = process_time()
    for index, cutoff in enumerate(CUTOFFS):
        lo = 200+5*index
        terms = monomials(lo, cutoff)
        rows = jets(cutoff)
        assert set(rows) == {(a, b) for a in range(cutoff) for b in range(cutoff)
                             if 4*a+31*b < 2*cutoff}
        bounds.append(height_check(terms, rows, lo, cutoff))
        first = rank_check(terms, rows, primes[0], 2, False)
        second = rank_check(terms, rows, primes[1], 3, True)
        assert first == second
        sizes.append((len(rows), len(terms), first))
    print("scale, precision, intervals, max matrix, min nullity", C, PRECISION,
          len(CUTOFFS), max(sizes), min(d for r, s, d in sizes))
    print("max lift/minor bits, min margin, CPU seconds",
          max(a for a, b, c in bounds), max(b for a, b, c in bounds),
          min(c for a, b, c in bounds), round(process_time()-begin, 4))


def theta_polynomial(limit, scale):
    coeffs = [0]*(limit+1)
    coeffs[0] = 1
    for i in range(1, isqrt(limit//scale)+1):
        coeffs[scale*i*i] = 2
    return fmpz_poly(coeffs)


def theta_products(limit):
    """Direct coefficient generation for small controls only."""
    theta = theta_polynomial(limit, 1)
    theta3 = theta_polynomial(limit, 3)
    cube = (theta**3).truncate(limit+1)
    return (cube*theta).truncate(limit+1), (cube*theta3).truncate(limit+1)


def character(d):
    if d % 12 in (1, 11):
        return 1
    if d % 12 in (5, 7):
        return -1
    return 0


def check_form(twisted, limit):
    """Verify all four Eisenstein components, including nonunit indices."""
    minus_three = (0, 1, -1)
    minus_four = (0, 1, 0, -1)
    total = [0]*(limit+1)
    total[0] = 1
    for d in range(1, limit+1):
        for e in range(1, limit//d+1):
            total[d*e] += d*(-character(d)+6*character(e)
                             +3*minus_three[e % 3]*minus_four[d % 4]
                             -2*minus_four[e % 4]*minus_three[d % 3])
    assert all(twisted[i] == value for i, value in enumerate(total))


def divisor_sums(n):
    sigma = twisted = 0
    for d in range(1, isqrt(n)+1):
        if n % d == 0:
            e = n//d
            assert d != e  # n is a nonsquare modulo 3
            sigma += d+e
            twisted += character(d)*d+character(e)*e
    return sigma, twisted


def controls():
    print("m, last index, cases, primes, parity aliases, largest alias v2, theta/proth ms")
    for m in (5, 7, 9, 11, 13):
        cap = min(1 << m, 1 << (18-m))
        values = [1+(k << m) for k in range(2, cap, 3)]
        start = process_time()
        ordinary, twisted = theta_products(values[-1])
        mid = process_time()
        proofs = [pow(3, (n-1)//2, n) == n-1 for n in values]
        end = process_time()
        if m == 7:
            check_form(twisted, 4096)
        aliases = []
        for n, prime in zip(values, proofs):
            sigma, signed = divisor_sums(n)
            assert ordinary[n] == 8*sigma and twisted[n] == -12*signed
            assert prime == bool(fmpz(n).is_prime())
            # At these small scales use s=m, where a size argument suffices.
            parity = int(ordinary[n]) % 32 == 16
            accept = parity and int(twisted[n]) % (1 << (m+2)) == 0
            assert accept == prime
            if parity and not prime:
                aliases.append((signed & -signed).bit_length()-1)
        print(m, values[-1], len(values), sum(proofs), len(aliases),
              max(aliases, default=0), round(1000*(mid-start), 3),
              round(1000*(end-mid), 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions to check the certificate")
    certificate()
    controls()
