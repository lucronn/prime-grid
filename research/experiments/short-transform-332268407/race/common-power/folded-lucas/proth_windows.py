"""Recover hidden prime positions from three or five fractional windows."""

from collections import Counter
from fractions import Fraction
from math import comb, gcd, isqrt, prod
from random import Random
from time import perf_counter
from typing import NamedTuple

from flint import arb, ctx, fmpz, fmpz_mat, fmpz_poly

from proth_rough import COUNT
from proth_shared import blind_product, last_block, start, width
from proth_subfield import proth_mask

TARGET_M = 332_192_752
TARGET_ODD = 5**24


class Plan(NamedTuple):
    degree: int
    precision: int
    slack: int
    lower: int
    upper: int

    @property
    def scale(self):
        return 1 << self.precision


TWO = Plan(2, 288, 4, 209, 220)
FOUR = Plan(4, 576, 6, 436, 448)


def raw_digits(numerator, denominator, shift, odd_bits, plan):
    """Only for small controls. Digit j starts after j*shift binary places."""
    windows = []
    for j in range(plan.degree + 1):
        start = (numerator << (shift*j)) % denominator
        windows.append((start << (plan.precision + odd_bits*j)) // denominator)
    return windows


def scaled(windows, odd, odd_bits, plan):
    assert 1 <= odd <= 1 << odd_bits
    result = []
    for j, value in enumerate(windows):
        assert 0 <= value < plan.scale << (odd_bits*j)
        result.append((value * odd**j >> (odd_bits*j)) % plan.scale)
    return result


def planted_digits(labels, shift, plan):
    """Five exact windows for a sum with planted positions at the requested spacing."""
    # Sum 2^(shift-1024) * weight / (1 + k * 2^shift).
    assert shift >= 2048 and len(labels) <= plan.degree
    assert all(0 < weight < 2**1024 for weight in labels.values())
    digits = []
    for j in range(plan.degree+1):
        width = plan.precision + 56*j
        phase = Fraction()
        for v, weight in labels.items():
            k = TARGET_ODD * v
            divisor = (1 << 1024) * k**(j+1)
            series = sum((-1)**i * k**(j-i) * pow(2, shift*(j-i), divisor)
                         for i in range(j+1))
            phase += Fraction((weight*series) % divisor, divisor)
        value = (phase % 1) * 2**width
        tail_bound = Fraction(1, 1 << min(3000, shift-width-2))
        assert tail_bound < value % 1 < 1-tail_bound
        digits.append(int(value))
    return digits


def check_reduction(matrix, reduced, transform):
    """Certify the first-vector guarantee with exact Gram-Schmidt lengths."""
    assert transform * matrix == reduced and abs(transform.det()) == 1
    gram = reduced * reduced.transpose()
    previous = 1
    norms = []
    for size in range(1, reduced.nrows()+1):
        block = fmpz_mat([[gram[i, j] for j in range(size)] for i in range(size)])
        determinant = int(block.det())
        assert determinant > 0
        norm = Fraction(determinant, previous)
        if norms:
            assert 2 * norm >= norms[-1]
        norms.append(norm)
        previous = determinant
    return norms


def relations(windows, plan, odd=TARGET_ODD, odd_bits=56, v_bits=30):
    """Return a short basis prefix containing the unknown selector polynomial."""
    d = plan.degree
    assert len(windows) == d + 1
    y = scaled(windows, odd, odd_bits, plan)
    weights = [1 << (v_bits*(d-j)) for j in range(d+1)]
    rows = [[0] * (d+2) for _ in range(d+2)]
    for j, weight in enumerate(weights):
        rows[j][j] = weight
        rows[j][-1] = y[j]
    rows[-1][-1] = plan.scale
    matrix = fmpz_mat(rows)
    reduced, transform = matrix.lll(transform=True, gram="exact")
    norms = check_reduction(matrix, reduced, transform)
    bound = (comb(2*d, d)+4) * weights[0]**2
    count = max((i+1 for i, norm in enumerate(norms) if norm <= bound), default=0)
    result = []
    for i in range(count):
        row = [int(reduced[i, j]) for j in range(d+2)]
        assert sum(x*x for x in row) <= (weights[0] << plan.slack)**2
        result.append(fmpz_poly([row[j]//weight for j, weight in enumerate(weights)]))
    return result


def extract(polynomials):
    """Recover positions by polynomial gcd. No moduli or candidate labels required."""
    if not polynomials:
        return None
    common = polynomials[0]
    for polynomial in polynomials[1:]:
        common = common.gcd(polynomial)
    factors = common.factor()[1]
    if any(f.degree() != 1 or e != 1 or f[0] != 1 for f, e in factors):
        return None
    values = sorted(int(f[1]) for f, _ in factors)
    if all(1 <= v < 1 << 30 and v % 6 == 1 for v in values):
        return values
    return None


def numeric_control(numerator, modulus, m, odd, bits, values, plan):
    """Recover the product of selected inputs before reading any prime labels."""
    B = odd << m
    odd_bits = (odd - 1).bit_length()
    windows = raw_digits(numerator, modulus, m, odd_bits, plan)
    polynomials = relations(windows, plan, odd, odd_bits, bits)
    # Small shifts allow carries. Evaluate the relations before taking their gcd.
    assert modulus * (1 << (plan.degree*bits+plan.slack+2)) < plan.scale
    recovered = gcd(*(int(polynomial(B)) for polynomial in polynomials))
    decoded = [v for v in values if recovered % (B*v+1) == 0]
    assert recovered == prod(B*v+1 for v in decoded)
    return decoded, extract(polynomials)


def collision_residue(modulus, B, m, values, divisor):
    """The extended shared product contains every prime factor of each composite."""
    M = width(m, B, max(values))
    assert M*M >= divisor-1
    size, parts = blind_product(divisor*modulus, B, M, False, multipliers=values)
    multiple = pow(prod(parts), modulus.bit_length()+1, divisor*modulus)
    assert multiple % divisor == 0
    return multiple // divisor, size


def blind_batch(m, odd, start, stop, plan=FOUR, *, use_factorial=True, use_collision=True):
    """Form the chosen common numerators before looking at any prime labels."""
    B = odd << m
    sieve = prod(q for q in range(2, stop) if fmpz(q).is_prime())
    values = [v for v in range(start, stop, 6) if gcd(B*v+1, sieve) == 1]
    assert values and len(values) >= 2
    modulus = prod(B*v+1 for v in values)
    divisor = 257
    residues = {}
    if use_factorial:
        residues["factorial"] = int((fmpz.fac_ui(B) // divisor) % modulus)
    if use_collision:
        value, size = collision_residue(modulus, B, m, values, divisor)
        residues[f"collision({size})"] = value
    bits = (stop-1).bit_length()
    decoded = {name: numeric_control(residue, modulus, m, odd, bits, values, plan)
               for name, residue in residues.items()}

    # Independent checks after extraction.
    if use_factorial:
        assert factorial_remainder(B, modulus, divisor) == residues["factorial"]
    primes = [v for v in values if fmpz(B*v+1).is_prime()]
    for numerator in residues.values():
        assert modulus // gcd(modulus, numerator) == prod(B*v+1 for v in primes)
    assert all((pow(3, (B*v)//2, 1+B*v) == B*v) == (v in primes) for v in values)
    assert decoded and all(numeric == primes for numeric, symbolic in decoded.values())
    print("blind", plan.degree, m, odd, start, stop, len(values), "numeric", primes,
          "polynomial agrees", {name: s == primes for name, (_, s) in decoded.items()})
    return len(primes)


def factorial_remainder(bound, modulus, divisor):
    """Product in fixed-size chunks, without a factorial routine."""
    result = 1
    for start in range(1, bound+1, 128):
        chunk = range(start, min(start+128, bound+1))
        result = result * prod(x for x in chunk if x != divisor) % modulus
    return result


def check_factor(B, v, M, prime):
    """Construct an exponent pair for each specified prime divisor, in either order."""
    cofactor = (1+B*v)//prime
    if prime <= M*M:
        giant = ((prime-2)//M + 1)*M
        baby = giant - (prime-1)
        branch = "small"
    elif cofactor <= M*M:
        j, baby = divmod(cofactor-2, M)
        assert 0 <= j < M
        giant = B*v - 1 - j*M
        branch = "cofactor"
    else:
        p, q = sorted((prime, cofactor))
        limit = isqrt(M*p//(v*q))
        for a in range(1, limit+1):
            b = (2*a*q+p)//(2*p)
            if abs(a*q-b*p)*(limit+1) <= p:
                break
        else:
            raise AssertionError("missing rational approximation")
        assert a <= b <= M and a*b*v <= 2*M
        r = a*b*v
        c, offset = (a*v, b) if prime == p else (b*v, a)
        assert c*offset == r
        first = start(B, M, r)
        j, baby = divmod(a*q+b*p-c//v-first, M)
        assert -1 <= j <= last_block(M, r)
        giant = c*B+offset-first-j*M
        branch = "extra" if j == -1 else "center"
    assert 0 <= baby < M and giant > baby and (giant-baby) % (prime-1) == 0
    assert pow(3, giant, prime) == pow(3, baby, prime)
    return branch


def all_factors():
    counts = Counter()
    for m in (32, 38):
        for odd in range(1, 18_000, 6):
            B = odd << m
            M = width(m, B, 7)
            for v in (1, 7):
                n = 1+B*v
                for q, _ in fmpz(n).factor():
                    if q != n:
                        counts[check_factor(B, v, M, int(q))] += 1
    assert counts["extra"] > 0
    print("divisor checks", dict(counts))


def verify_bounds(plan):
    assert TARGET_ODD.bit_length() == 56
    assert (TARGET_ODD*(6*2**27-5)).bit_length() == 86
    assert 2**55 < TARGET_ODD
    assert 2**28 + 2*(1 + 66_438_587) + 7_826_559 < 2**29
    d = plan.degree
    ratio = 2**(d+1) + Fraction(51, 100)**2 * (2**(d+2)-2)
    assert ratio * (comb(2*d, d)+4) < 2**(2*plan.slack)
    coefficients = [2**(plan.slack+30*j) for j in range(d+1)]
    count = prod(2*a + 1 for a in coefficients)
    eps = Fraction(coefficients[-1] + 2*sum(coefficients), plan.scale)
    assert eps * 2**plan.upper < 1
    prime_count = (2**plan.upper - plan.upper - 1)//plan.upper - 2**plan.lower
    bad_primes = 2*(d*332_192_839//plan.lower)
    assert count*bad_primes*2**80 < prime_count
    density = arb(160_846_800) / 10**15
    hit = sum(comb(COUNT, k)*density**k * (1-density)**(COUNT-k) for k in range(1, d+1))
    assert hit > arb(1)/2
    print("window lengths", [plan.precision + 56*j for j in range(d+1)], "modeled hit", hit)


def exercise(plan, seed=912345):
    """Check exact rational controls, then planted positions at the real spacing."""
    rng = Random(seed)
    mask = proth_mask()
    cases = 0
    planted = 0
    elapsed = 0
    for r in range(plan.degree+1):
        for _ in range(20):
            values = set()
            while len(values) < r:
                j = rng.randrange(2**27)
                if mask[j//8] >> (j % 8) & 1:
                    values.add(1 + 6*j)
            m = 2048
            B = TARGET_ODD << m
            denominator = prod(1+B*v for v in values)
            while True:
                numerator = rng.randrange(denominator)
                if gcd(numerator, denominator) == 1:
                    break
            windows = raw_digits(numerator, denominator, m, 56, plan)
            y = scaled(windows, TARGET_ODD, 56, plan)
            for j, digit in enumerate(y):
                offset = (plan.scale*numerator*B**j - digit*denominator) % (plan.scale*denominator)
                assert offset < 2*denominator
            start = perf_counter()
            decoded = extract(relations(windows, plan))
            elapsed += perf_counter() - start
            assert decoded == sorted(values)
            cases += 1
            if r:
                labels = {v: rng.randrange(1, 2**1024) for v in sorted(values)}
                supplied = sum((Fraction(weight << (m-1024), 1+B*v)
                                for v, weight in labels.items()), Fraction())
                assert planted_digits(labels, m, plan) == raw_digits(
                    supplied.numerator, supplied.denominator, m, 56, plan)
                long_windows = planted_digits(labels, TARGET_M, plan)
                assert extract(relations(long_windows, plan)) == sorted(values)
                planted += 1
    print("separated-window controls and decoder seconds", cases, elapsed)
    print("planted positions at target spacing", planted)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    for plan in (TWO, FOUR):
        verify_bounds(plan)
        exercise(plan, 912345+plan.degree)
    batches = [
        (20, 1, 31, 61),
        (20, 1, 25, 61),
        (20, 1, 7, 25),
        (20, 1, 7, 61),
        (20, 1, 1, 68),
    ]
    assert [blind_batch(*case) for case in batches] == [0, 1, 2, 3, 4]
    assert [blind_batch(*case, TWO) for case in batches[:3]] == [0, 1, 2]
    assert blind_batch(10, 2065, 1, 32, use_collision=False) == 4
    assert blind_batch(32, 3193, 1, 8, use_factorial=False) == 1
    all_factors()
