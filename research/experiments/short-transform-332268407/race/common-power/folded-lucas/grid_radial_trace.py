"""Read zero, one, two or more Proth hits from a fixed-point count."""
from itertools import combinations
from math import gcd, isqrt, prod
from random import Random
from time import process_time

from flint import ctx, fmpz

from grid_record_pixels import viewer_rows
from proth_eta import COUNT, EXPONENT

D_BITS = 110_730_991
A = (2**57+1)//9
B = 2**27-1
SIZE = 27*A*B


def coefficients(m, d, modulus):
    return (1+pow(2, d+2, modulus)) % modulus, 3*pow(2, d+m, modulus) % modulus


def decode(value, m=EXPONENT, d=D_BITS, a=A, b=B):
    """Return the sorted h multipliers. None signals at least three primes."""
    if value % 3:
        return ()
    if value % 27 == 0:
        return None
    hits = 1 if value % 9 else 2
    constant, scale = coefficients(m, d, a)
    assert constant == 0
    product = value*pow(scale, -hits, a) % a
    # Lift using the known product residue h1 ... hr = 2^r mod 3.
    product += a*((2**hits-product)*pow(a, -1, 3) % 3)
    if hits == 1:
        return (product,)
    constant, scale = coefficients(m, d, b)
    pair_sum = (value-constant**2-scale**2*product)*pow(constant*scale, -1, b) % b
    address_sum = (pair_sum-4)*pow(3, -1, b) % b
    total = 4+3*address_sum
    discriminant = total**2-4*product
    gap = isqrt(discriminant)
    assert gap**2 == discriminant and gap > 0
    return ((total-gap)//2, (total+gap)//2)


def direct(modulus, d):
    """Count every solution modulo P² for small P, using no local prime flags."""
    square = modulus**2
    degree = 2**d
    shift = pow(3, degree, square)
    count = 0
    for x in range(square):
        y = pow(x, degree, square)
        term = (y+1)*(y*y+1) % square
        count += (x*term**2*(y+shift)) % square == 0
    return count


def lifted(modulus, d):
    """Scan P representatives and count all P lifts of each by a linear congruence."""
    square = modulus**2
    degree = 2**d
    shift = pow(3, degree, square)
    count = 0
    for x in range(modulus):
        y = pow(x, degree, square)
        term = (y+1)*(y*y+1) % square
        value = x*term**2*(y+shift) % square
        if value % modulus:
            continue
        # f(x) = x H(x^D), so f'(x) = H(y) + D y H'(y).
        derivative_term = 3*y*y+2*y+1
        derivative_h = 2*term*derivative_term*(y+shift)+term*term
        derivative = term**2*(y+shift)+degree*y*derivative_h
        lifts = gcd(derivative, modulus)
        if (value//modulus) % lifts == 0:
            count += lifts
    return count


def weighted(modulus, d):
    """Use only P, weighting the fixed points by the number of allowed lifts."""
    degree = 2**d
    shift = pow(3, degree, modulus)
    total = 0
    for x in range(modulus):
        y = pow(x, degree, modulus)
        term = (y+1)*(y*y+1) % modulus
        if x*term*(y+shift) % modulus == 0:
            total += gcd(term, modulus)
    return total


def grids():
    started = process_time()
    # Small cases use directly checked label-specific exclusion of unwanted roots.
    # In particular 65 demonstrates a composite outside the exclusion hypothesis.
    for n in (17, 41, 65, 161, 257, 641):
        assert direct(n, 3) == lifted(n, 3)
    assert direct(65, 1) > 1
    print("Direct counts matched lifted counts for six single moduli")
    for first, second in ((257, 641), (257, 1025), (641, 1025)):
        count = lifted(first*second, 3)
        assert count == weighted(first*second, 3) == lifted(first, 3)*lifted(second, 3)

    m, d, a, b = 13, 9, 683, 511
    hs = tuple(range(2, 26, 3))
    labels = [1+(h << m) for h in hs]
    assert max(labels) < 2**(2*(d+1)) and m >= d+3
    assert max(hs)**2 < 3*a and 2*(len(hs)-1) < b
    flags = viewer_rows(f"process.stdout.write(primeProgression({labels[-1]},8,{3<<m}).reverse());")
    assert list(flags) == [int(fmpz(n).is_prime()) for n in labels]
    counts = [lifted(n, d) for n in labels]
    for n, count, prime in zip(labels, counts, flags, strict=True):
        assert count == weighted(n, d) == (1+2**d*(3*n+1) if prime else 1)
    # Shared prime divisors of different labels have only the zero root.
    histogram = [0]*4
    for mask in range(1 << len(labels)):
        indices = [i for i in range(len(labels)) if mask >> i & 1]
        word = prod(counts[i] for i in indices) % (27*a*b)
        expected = tuple(hs[i] for i in indices if flags[i])
        assert decode(word, m, d, a, b) == (expected if len(expected) <= 2 else None)
        histogram[min(len(expected), 3)] += 1
    print("Eight labels, root counts, subset histogram, CPU seconds", labels, counts, histogram, process_time()-started)


def controls():
    m, d = EXPONENT, D_BITS
    assert m == 332_192_807 and COUNT == 2**26 and m % 2 == 1
    assert 2*(d+1) <= m and 3*(d+1)-1 > m+28
    assert d % 114 == 55 and d % 6 == 1
    assert gcd(A, B) == gcd(27, A*B) == 1
    assert SIZE.bit_length() == 86
    assert (3*COUNT-1)**2 < 3*A and 2*(COUNT-1) < B
    assert coefficients(m, d, 9) == (0, 3)
    constant, scale = coefficients(m, d, A)
    assert constant == 0 and gcd(scale, A) == 1
    constant, scale = coefficients(m, d, B)
    assert (constant, scale) == (2**24+1, 24) and gcd(constant*scale, B) == 1
    rng = Random(92829592)
    population = range(2, 3*COUNT, 3)
    def check(hs):
        # Supply planted prime positions. No primality claim for these full-size inputs.
        word = 1
        for h in hs:
            n = (1+h*pow(2, m, SIZE)) % SIZE
            word = word*(1+pow(2, d, SIZE)*(3*n+1)) % SIZE
        assert decode(word) == (tuple(sorted(hs)) if len(hs) <= 2 else None)
    corners = (2, 5, 8, 3*COUNT-7, 3*COUNT-4, 3*COUNT-1)
    for length in range(len(corners)+1):
        for hs in combinations(corners, length):
            check(hs)
    for i in range(10000):
        check(rng.sample(population, (1, 2, 2, 3, 12)[i % 5]))
    print("Modulus, bits, supplied-position checks", SIZE, SIZE.bit_length(), 10064)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    controls()
    grids()
