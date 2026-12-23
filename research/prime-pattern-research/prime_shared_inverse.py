"""Check reciprocal finite factors and their high-degree corrections over GF(2)."""

from collections import Counter
from math import gcd, isqrt, prod

from prime_cache_rank import binary_rank
from prime_moment_row import check_polynomial, monomial
from prime_row_forward import indices
from prime_row_shared import LENGTH, rectangle
from primitive import divide, multiply, phi, rotate
from structure import primes_through
from theta_decode import Field


def reciprocal_index(n):
    return n % 16 in (1, 3, 7, 9, 13, 15) or n % 32 == 16


def jacobi_index(n):
    return n % 16 in (0, 5, 11)


def finite(limit, accept):
    """Ordinary coefficient clip after each binomial multiplication."""
    mask = (1 << (limit+1))-1
    value = 1
    for n in range(1, limit+1):
        if accept(n):
            value ^= (value << n) & mask
    return value


def theta(limit):
    """Independent bilateral quadratic sums."""
    bound = isqrt(limit)+2
    euler = jacobi = 0
    for j in range(-bound, bound+1):
        a, b = j*(3*j-1)//2, 8*j*j+3*j
        if a <= limit:
            euler ^= 1 << a
        if b <= limit:
            jacobi ^= 1 << b
    return euler, jacobi


def multiplication_rank(value, modulus):
    a, b = modulus, value
    while b:
        a, b = b, divide(a, b)[1]
    return modulus.bit_length()-a.bit_length()


def primitive_projector(odd, dyadic):
    radical = prod(p for p in primes_through(odd) if odd % p == 0)
    return sum(1 << (i*dyadic) for i in range(odd) if gcd(i, odd) == odd//radical)


def collapse_checks():
    stats = Counter()
    for odd in range(1, 32, 2):
        for dyadic in (32, 64, 128, 256):
            period = odd*dyadic
            euler = jacobi = combined = reciprocal = 1
            em = jm = 0
            for n in range(1, period+1):
                if n % odd == 0:
                    weight = n & -n
                    em += weight
                    jm += weight*jacobi_index(n)
                if euler:
                    euler ^= rotate(euler, n, period)
                if jacobi and jacobi_index(n):
                    jacobi ^= rotate(jacobi, n, period)
                if combined and not jacobi_index(n):
                    combined ^= rotate(combined, n, period)
                elif combined:
                    combined ^= rotate(combined, 2*n, period)
                if reciprocal_index(n):
                    reciprocal ^= rotate(reciprocal, n, period)
                assert (euler == 0) == (em >= dyadic)
                assert (jacobi == 0) == (jm >= dyadic)
                assert (combined == 0) == (em+jm >= dyadic)
                stats["factor endpoints"] += 1
            projector = primitive_projector(odd, dyadic)
            expected = 0
            for j in range(1, 16, 2):
                expected ^= rotate(projector, j*period//16, period)
            assert expected == reciprocal
            assert rotate(reciprocal, period//8, period) == reciprocal
            degree = phi(odd).bit_length()-1
            support = prod(p-1 for p in primes_through(odd) if odd % p == 0)
            assert reciprocal.bit_count() == 8*support
            stats["weight differs from eight times degree"] += support != degree
            assert multiplication_rank(reciprocal, (1 << period)+1) == degree*dyadic//8
            if period <= 512:
                assert binary_rank(rotate(reciprocal, i, period)
                                   for i in range(period)) == degree*dyadic//8
                stats["direct ranks"] += 1
            stats["projectors"] += 1
    print("collapse checks", dict(stats))


def projected(word, width, step):
    """Remainder by Phi_width(z^step), working a whole step at a time."""
    polynomial = phi(width)
    degree = polynomial.bit_length()-1
    shifted = sum(1 << (i*step) for i in indices(polynomial))
    block = (1 << step)-1
    for j in range(width-1, degree-1, -1):
        chunk = (word >> (j*step)) & block
        if chunk:
            word ^= multiply(chunk, shifted) << ((j-degree)*step)
    return word


def regularized(width, odd, dyadic):
    period = odd*dyadic
    step = period//width
    target = {period//i: i for i in (1, 2, 4)}
    value = 1
    answers = {}
    mask = (1 << period)-1
    for n in range(1, period+1):
        if n % width and reciprocal_index(n):
            value ^= ((value << n) & mask) | (value >> (period-n))
        if n in target:
            answers[target[n]] = projected(value, width, step)
    return answers


def unit_checks():
    counts = Counter()
    for width in (7, 31, 63, 127, 255):
        for multiple in ((1, 3, 5, 31) if width == 31 else (1,)):
            for dyadic in (32, 64, 128, 256, 512):
                if multiple != 1 and dyadic > 128:
                    continue
                answers = regularized(width, width*multiple, dyadic)
                for divisor, value in answers.items():
                    group = "outside" if width == 7 else "inside"
                    counts[group, divisor, value == 1] += 1
                if width != 7:
                    if dyadic >= 64:
                        assert answers[1] == 1
                    if dyadic >= 256:
                        assert answers[2] == 1
                    if dyadic >= 512:
                        half = width*multiple*dyadic//2
                        upper, lower = divmod(answers[4], 1 << half)
                        assert projected(upper ^ lower, width, half//width) == 1
                        counts["quarter involutions"] += 1
    print("unit checks (group, period divisor, equals one)", dict(counts))


def carry_checks():
    limit = 2048
    mask = (1 << (limit+1))-1
    euler, jacobi = theta(limit)
    assert finite(limit, lambda n: True) == euler
    assert finite(limit, jacobi_index) == jacobi
    norm = multiply(euler, jacobi) & mask
    assert rectangle(limit*96+31) & mask == norm
    assert multiply(finite(limit, reciprocal_index), norm) & mask == 1
    for h in (17, 31, 49, 127, 337):
        small = sum(1 << (h*i) for i in indices(norm) if h*i <= limit)
        factors = finite(limit, lambda n: n % h and reciprocal_index(n))
        assert multiply(factors, norm) & mask == small
    # Here the nonzero multiple-of-31 coefficient addresses are skipped.
    # Compute the full high carry independently of the cyclic formula.
    width, step = 31, 64
    period = width*step
    value = 1
    for j in range(1, period+1):
        if j % width and reciprocal_index(j):
            value ^= value << j
    raw = multiply(value, norm % (1 << period))
    low = raw % (1 << period)
    assert low == sum(1 << (width*i) for i in indices(norm) if width*i < period)
    carry = 0
    window = (1 << period)-1
    high = raw >> period
    while high:
        carry ^= high & window
        high >>= period
    folded = projected(carry, width, step)
    ordinary = projected(norm & window, width, step)
    assert projected(low, width, step) ^ folded == ordinary
    assert folded and projected(low, width, step) != ordinary
    print("ordinary prefix, raw degree, carry bits, reduced weight",
          limit+1, raw.bit_length()-1, carry.bit_count(), folded.bit_count())


def carry_addresses():
    """Propagate the ordinary prefix and all folded higher blocks separately."""
    width, step = 31, 31*64
    period = width*step
    mask = (1 << period)-1
    product = multiply(*theta(period-1))
    low, high = product & mask, product >> period
    expected = projected(low ^ high, width, step)
    for n in range(1, period):
        if n % width and reciprocal_index(n):
            high ^= rotate(high, n, period) ^ (low >> (period-n))
            low ^= (low << n) & mask
    assert all(i % width == 0 for i in indices(low))
    folded = projected(high, width, step)
    assert projected(low, width, step) ^ folded == expected
    # The queried residue within each block is nonzero modulo width.
    stripe = sum(1 << i for i in range(0, step, width))
    addresses = ((1 << step)-1) ^ stripe
    used = 0
    for i in range(width-1):
        assert ((folded ^ expected) >> (step*i)) & addresses == 0
        used |= (folded >> (step*i)) & addresses
    assert used
    print("carry-only addresses, nonzero replies", addresses.bit_count(), used.bit_count())


def public_checks():
    field = Field(21)
    alpha = field.generator()
    ranks = []
    for exponents in ((1,), (1, 3)):
        modulus = check_polynomial(field, alpha, exponents)
        assert monomial(LENGTH, modulus) == 1
        for power in exponents:
            assert all(field.power(alpha, power*LENGTH//p) != 1 for p in (7, 127, 337))
        assert modulus.bit_length() == 21*len(exponents)+1
        # On C=l the primitive projector restricts to one. Keep all 32
        # dyadic multiplicities in each component, even in this small check.
        lifted = sum(1 << (32*j) for j in indices(modulus))
        inverse = 0
        for j in range(1, 16, 2):
            inverse ^= monomial(2*j*LENGTH, lifted)
        rank = multiplication_rank(inverse, lifted)
        assert rank == 4*(modulus.bit_length()-1)
        ranks.append(rank)
    print("public order, ranks at multiplicity 32", LENGTH, ranks)


if __name__ == "__main__":
    collapse_checks()
    unit_checks()
    carry_checks()
    carry_addresses()
    public_checks()
