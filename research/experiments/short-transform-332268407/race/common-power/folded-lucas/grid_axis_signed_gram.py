"""Signed reciprocal checks for the two-sided Gram bound."""
from fractions import Fraction
from itertools import product
from math import gcd, lcm, prod
from time import process_time

from flint import ctx, fmpz, fmpz_mat

from grid_axis_packed import DEPTH, OFF, choices, multiplier


STEP_BOUND = Fraction(257, 2048)
ROWS = 18


def packed_squares(depth):
    bits = choices(depth, 1)
    return [int(multiplier(j, 1, bits))**2 for j in range(1 << depth)]


def small_signed_checks():
    """Check exact denominators, determinants and prime products for all ternary masks."""
    x = packed_squares(3)
    unit = 1 << 36
    labels = [1 + unit*v for v in x]
    assert labels[-1] < unit**2 and all(n % 12 == 5 for n in labels)
    common = lcm(*labels)
    exponent = unit*x[0]*x[-1]//2
    shared = pow(3, exponent, common) + 1
    primes = [bool(fmpz(n).is_prime()) for n in labels]
    assert sum(primes) == 2
    entries = []
    for v, u, n in zip(x, reversed(x), labels, strict=True):
        column = fmpz_mat([[u**2], [u**3], [v**3], [v**4]])
        entries.append((common//n)*(column*column.transpose()))
    counts = [0, 0, 0]
    for signs in product((-1, 0, 1), repeat=len(x)):
        if sum(map(abs, signs)) < 4:
            continue
        prime_product = prod(n for n, p, sign in zip(labels, primes, signs, strict=True)
                             if p and sign)
        for magnitudes in ((1,)*len(x), (2, 3)*4):
            numerator, gram = 0, fmpz_mat(4, 4)
            for entry, n, sign, scale in zip(entries, labels, signs, magnitudes, strict=True):
                numerator += sign*scale*(common//n)
                gram += sign*scale*entry
            den = common//gcd(common, numerator)
            determinant = gram.det()
            assert determinant and (den*determinant) % common**4 == 0
            assert gcd(den, shared) == prime_product
            counts[0] += 1
            counts[1] += determinant < 0
            counts[2] += prime_product > 1
    print("Exact masks with weights, negative determinants, prime products above one", *counts)


def check_replacements(x, unit):
    """Evaluate the squared determinant quotients for the full pair of 18-row blocks."""
    assert x[0]*unit >= 256
    assert all(b >= 2*a for a, b in zip(x, x[1:]))
    assert len({a*b for a, b in zip(x, reversed(x), strict=True)}) == 1
    labels = [1 + unit*v for v in x]
    checked = 0
    sums = []
    # Both blocks see the same decreasing coordinates, with opposite label orders.
    points = x[::-1]
    for power, ordered in ((2, labels), (3, labels[::-1])):
        total = 0.0
        for r, old in enumerate(points[:ROWS]):
            others = points[:r] + points[r+1:ROWS]
            base = old**power * prod(old-v for v in others)
            for k in range(ROWS, len(x)):
                new = points[k]
                changed = new**power * prod(new-v for v in others)
                ratio = Fraction(changed**2 * ordered[r], base**2 * ordered[k])
                assert ratio <= STEP_BOUND**(k-r)
                total += float(ratio)
                checked += 1
        sums.append(total)
    print("Replacement checks and unweighted squared norms", checked, *sums)


def full_cost():
    error = 3*STEP_BOUND/(1-STEP_BOUND)**2
    assert error < Fraction(1, 2)
    print("Upper bound on squared perturbation for weight ratio 3/2", error)
    # Five intervening columns separate the two extreme blocks at support 41.
    assert 160**2 * STEP_BOUND**5 < 1
    assert 2*error*Fraction(161, 160)**2 < 1
    assert ROWS == 18
    degrees = sum(2*i for i in range(2, 20)) + sum(2*i-1 for i in range(3, 21))
    assert degrees == 774
    upper = (prod(choices(DEPTH, OFF, 48))**2).bit_length()
    assert upper == 8_396_658
    width = ROWS*(332_192_810 + 332_184_760) - degrees*upper - 2*ROWS
    assert width == 5_459_782_932
    traffic = Fraction(3*4*199*2*width, 100*8)
    years = traffic*340_589_466/(320_000_000_000*365*86400)
    assert years > Fraction(110_008, 100_000)
    print("Unit signs, log2 denominator floor, modeled write/read years", width, float(years))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    small_signed_checks()
    check_replacements(packed_squares(6), 1 << 210)
    check_replacements([1 << i for i in range(64)], 256)
    full_cost()
    print("Single-thread CPU seconds after imports", process_time()-start)
