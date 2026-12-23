"""A common rational series and block evaluation for the 33-position grid."""

from math import gcd, lcm
from time import process_time

from flint import ctx, fmpz, fmpz_mod_poly_ctx, nmod_poly

from grid_companion_digit import CONTROL, TOTAL, strong, strong_targets
from grid_companion_projection import SHIFTS
from proth_binary_interval import COUNT, LIMIT, offset
from proth_interval_nodes import batch_inverse, interval


def geometric(first, step, weight, width, blocks, p):
    """Sum weight^j/(1-first*step^j) using one doubled block and multipoint evaluation."""
    ring = fmpz_mod_poly_ctx(p)
    numerator, denominator = ring([1]), ring([1, -1])
    size = 1
    while size < width:
        factors = [1]
        for _ in range(size):
            factors.append(factors[-1]*step % p)
        shifted_num = ring([c*v for c, v in zip(numerator.coeffs(), factors)])
        shifted_den = ring([c*v for c, v in zip(denominator.coeffs(), factors)])
        numerator = numerator*shifted_den + weight*shifted_num*denominator
        denominator *= shifted_den
        step, weight = step*step % p, weight*weight % p
        size *= 2
    assert size == width
    starts = [first]
    for _ in range(1, blocks):
        starts.append(starts[-1]*step % p)
    values = numerator.multipoint_evaluate(starts)
    inv = batch_inverse([int(v) for v in denominator.multipoint_evaluate(starts)], p)
    result = 0
    for value, reciprocal in reversed(list(zip(values, inv))):
        result = (weight*result + int(value)*reciprocal) % p
    return result


def point(y, p, x, width, blocks):
    """All 96 targets at the field point x with exact integer bitmap weights."""
    phase = pow(x, int(y % (p-1)), p)
    answer = 0
    for i, u in enumerate(SHIFTS):
        factor = 1
        if u != 1:
            negatives = (abs(u-1) & -abs(u-1)).bit_length()-1
            factor = negatives + phase*phase % p
        first = phase*pow(x, 5*u, p) % p
        value = geometric(first, pow(x, 6*u, p), 1 << 33, width, blocks, p)
        answer = (answer + (1 << i)*factor*value) % p
    return answer


def check_coefficients():
    """Direct coefficient shifts versus ordinary strong tests on a scaled grid."""
    y = lcm(*(offset(j) for j in range(8)))**2 << 337
    p = CONTROL
    e = y//2+10**17
    target_bitmap = series_bitmap = 0
    tests = 0
    for j in range(8):
        a = offset(j)
        for pos, u in enumerate(SHIFTS):
            i = 33*j+pos
            n = y//a + u
            d = y+a*u
            assert gcd(n, p*y) == 1
            passed = pow(p, y//2, n) == n-1 if pos == 0 else strong(n, a, p)
            target_bitmap += int(passed) << i
            targets = [(y//2, -1)] if pos == 0 else strong_targets(n, a)
            for t, sign in targets:
                delta = y*(pow(p, e, d) - sign*pow(p, e-t, d))
                series_bitmap += int(delta % d == 0) << i
                tests += 1
    assert target_bitmap == series_bitmap
    print("Scaled targets, strong passes", tests, series_bitmap.bit_count())


def check_jets():
    """Check literal numerator expansions at every scalar, including nonunits."""
    cases = 0
    for p, r, e in ((2, 3, 9), (3, 2, 7), (5, 2, 6)):
        modulus = p**r
        depth = p**(e-3-r+1)
        y = 4
        for x in range(modulus):
            variable = nmod_poly([x, 1], modulus)
            for sign in (-1, 1):
                values = [variable.pow_trunc(y*(p**e+sign*p**(e-t)), depth)
                          for t in (1, 2, 3)]
                assert values[0] == values[1] == values[2]
                cases += 1
    print("Literal scalar jet checks", cases)
    # A scaled binary bitmap. The two exponents differ by a multiple of 2^(m+2).
    m, bits, depth = 7, 13, 16
    loss = (depth-1).bit_length()-1
    first_hidden = bits - (m+2-loss)
    modulus = 2**bits
    for x in range(16):
        variable = nmod_poly([x, 1], modulus)
        difference = variable.pow_trunc(5 << m, depth)-variable.pow_trunc(1 << m, depth)
        assert (difference*(1 << first_hidden)).is_zero()
    hidden = 186964201+2-29
    cutoff = TOTAL-hidden
    centers = COUNT - (cutoff+32)//33
    assert hidden - centers == 181_298_593
    print("Binary cutoff, invisible neighbors", cutoff, hidden-centers)


def full_point():
    _, y = interval()
    p, x = CONTROL, 2
    assert fmpz(p).is_prime()
    # A p-divisor would invalidate cancellation of the p-power in the coefficient.
    residue = int(y % p)
    for u in SHIFTS:
        a = -residue*pow(u, -1, p) % p
        assert a > LIMIT or a % 6 != 5
    r = (TOTAL+207)//208
    period = lcm(*range(1, 17))
    assert period == 720720 and 256*period+1 < 332192815
    assert r < 1 << 21
    direct = 0
    phase = pow(x, int(y % (p-1)), p)
    for j in range(64):
        a = offset(j)
        for pos, u in enumerate(SHIFTS):
            divisor = 1-phase*pow(x, a*u, p) % p
            inv = pow(divisor, -1, p)
            # The power of two in n-1 is fixed by u-1 throughout this row.
            signs = [-1] if pos == 0 else [s for _, s in strong_targets((1 << 30)+u, a)]
            for sign in signs:
                direct += (1 << (33*j+pos))*pow(phase, 1+sign, p)*inv
    assert direct % p == point(y, p, x, 8, 8)
    start = process_time()
    result = point(y, p, x, 4096, COUNT//4096)
    print("Full point at 2, CPU seconds", result, round(process_time()-start, 4))


if __name__ == "__main__":
    ctx.threads = 1
    check_coefficients()
    check_jets()
    full_point()
