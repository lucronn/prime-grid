"""Check rational near-endpoint seeds and fractional Lucas traces on tiny controls."""

from fractions import Fraction
from time import process_time

from flint import ctx, fmpz, fmpz_mod_poly_ctx

from grid_census_pole import advance


KNOWN = (3, 5, 7, 13, 17, 19, 31, 61, 89, 107, 127)


def fixed_prefixes(length):
    """Exact Taylor sums for a quarter angle at y=12."""
    term = total = Fraction(2)
    yield total
    for k in range(length):
        term *= Fraction(3 * (16 * k*k - 1), 4 * (2*k + 1) * (2*k + 2))
        total += term
        degree = k + 1
        assert total.denominator == 1 << (4*degree - degree.bit_count() - 1)
        assert 0 < abs(total.numerator) < 48**degree
        yield total


def modular_checks():
    prefixes = list(fixed_prefixes(128))
    hits = []
    comparisons = 0
    signs = {0: 0, -1: 0}
    for p in range(3, 256, 2):
        modulus = (1 << p) - 1
        t = 1 << (3*p - 2)
        seed = (2 - 3 * pow(t, -1, modulus)) % modulus
        assert seed == -10 % modulus
        endpoint = advance(seed, p-2, modulus)
        assert (endpoint == 0) == (advance(4, p-2, modulus) == 0)
        for x in (4, seed):
            previous, current = 2, x
            for i in range(1, 130):
                if i % 2:
                    symbol = int(fmpz(2 - current).jacobi(modulus))
                    assert symbol in signs
                    signs[symbol] += 1
                previous, current = current, (x * current - previous) % modulus
        if endpoint:
            continue
        hits.append(p)
        n = 1 << (p-2)
        term = total = 2
        for k, expected in enumerate(prefixes):
            assert (total * expected.denominator - expected.numerator) % modulus == 0
            if 229*k <= 41*(p-1):
                assert total != 0
            comparisons += 1
            denominator = (2*k + 1) * (2*k + 2)
            if 2*k + 2 >= modulus:
                break
            term = term * (k*k - n*n) * 12 * pow(denominator, -1, modulus) % modulus
            total = (total + term) % modulus
    assert tuple(hits) == KNOWN
    print("127 endpoints, exponents giving Mersenne primes", hits)
    print("Matched Taylor partial sums", comparisons, "norm symbols", signs)


def rounding_checks():
    count = 0
    for p in range(3, 14, 2):
        n = 1 << (p-2)
        t = 1 << (3*p - 2)
        numerator, denominator = 2*t - 3, t
        for _ in range(p-2):
            numerator = numerator**2 - 2 * denominator**2
            denominator **= 2
        assert numerator % 2 == 1 and denominator == t**n
        assert 0 < (2*denominator - numerator) * (1 << (p+2)) < 3*denominator
        term = partial = 2 * denominator
        for k in range(n):
            gap = abs(numerator - partial)
            term, remainder = divmod(term * 3 * (k*k - n*n), t * (2*k+1) * (2*k+2))
            assert remainder == 0 and abs(term) <= 2 * gap and gap > 1
            partial += term
            count += 1
        assert numerator == partial
    print("Proper truncations failing exact rounding", count)


def branch_checks():
    checked = mirrors = 0
    for p in (3, 5, 7, 13):
        order = 1 << p
        modulus = order - 1
        variable = fmpz_mod_poly_ctx(modulus).gen()
        formal = 2 - variable
        for _ in range(p):
            formal = formal**2 - 2
        error = formal - (2 - variable)
        assert error.truncate(order//2).is_zero() and error[order//2] != 0
        for x in (4, -10):
            row = [2, x % modulus]
            for _ in range(2, order):
                row.append((x * row[-1] - row[-2]) % modulus)
            polynomial = variable**2 - 2
            for h in range(2, min(p, 5) + 1):
                degree = 1 << h
                polynomial = polynomial**2 - 2
                for shift in range(0, min(65, order//degree)):
                    plus = row[(degree*shift + 1) % order]
                    minus = row[(degree*shift - 1) % order]
                    for value in {plus, minus}:
                        assert (polynomial - value).is_irreducible()
                        checked += 1
                    if degree == 4 and 0 < shift < order//8:
                        assert plus != minus
                        assert (row[order//4 + shift] + row[order//4 - shift]) % modulus == 0
                        mirrors += 1
    print("Irreducible branch polynomials", checked, "reflections", mirrors)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    modular_checks()
    rounding_checks()
    branch_checks()
    assert 48**41 < 2**229
    print("Provably nonzero through degree", 41*(332268407-1)//229)
    print("Replay CPU seconds", round(process_time() - start, 3))
