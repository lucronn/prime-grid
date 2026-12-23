"""Test negative powers as a way to change the low terms of the weight sum."""

from math import gcd, isqrt
from time import process_time

from flint import ctx

from proth_diffusion_bands import rank
from proth_diffusion_bridge import L
from proth_diffusion_highdigits import branches
from proth_diffusion_scalar import monomials, power
from proth_diffusion_slope import direct
from proth_diffusion_weightmerge import expand_delta
from proth_diffusion_weightsections import in_delta
from proth_eta_paths import substitute


def representatives(modulus):
    return range(1, modulus // 2, 2)


def check_trace(n):
    """Build the whole trace before division, then substitute into the polynomial."""
    block = 1 << n
    modulus = block // 2
    stride = block * modulus
    bound = (modulus**2 // 4 - 1) // 3 + stride * (modulus // 4 - 1) // 2
    precision = bound + 65
    small = (precision - 1) // stride + 1
    theta = {}
    roots = {}
    radius = isqrt(precision - 1)
    for b in representatives(modulus):
        theta[b] = sum(
            1 << (y * y)
            for y in range(-radius + (b + radius) % modulus, radius + 1, modulus)
        )
        order, unit = list(branches(b, n - 4, small))[-1]
        assert order == (b - 1) // 2
        roots[b] = substitute(unit << order, small)
    checks = terms = 0
    for a in representatives(modulus):
        if a == 1:
            continue
        k, residue = divmod(a * a, block)
        twist = pow(a, -1, modulus)
        numerator = 0
        for b in representatives(modulus):
            index = b * twist % modulus
            root = roots[min(index, modulus - index)]
            for degree in monomials(root):
                numerator ^= theta[b] << (stride * degree)
        polynomial = in_delta(numerator % (1 << precision), precision)
        assert polynomial.bit_length() <= bound + 1
        assert polynomial % (1 << (k * block)) == 0
        polynomial >>= k * block
        target = 1 + block * (29 * block // 128)
        series = expand_delta(polynomial, target + 1)
        assert series % (1 << (block + 1)) == (1 << residue)
        assert series >> target == 0
        checks += 1
        terms += polynomial.bit_count()
    print("Block, polynomials, total terms", block, checks, terms)


def check_physical(n):
    """Evaluate all relevant q coefficients before tracing at a reduced prize index."""
    block = 1 << n
    modulus = block // 2
    target = 1 + 29 * block**2 // 128
    assert (modulus - 1) ** 2 > target and (target - 1) % block == 0
    unit = sum(1 << (t * t - 1) for t in range(1, isqrt(modulus) + 1, 2))
    roots = {}
    for a in representatives(modulus):
        order, value = list(branches(a, n - 4, 8))[-1]
        assert order == (a - 1) // 2 and value & 1
        roots[a] = order
    hits = checks = 0
    for a in representatives(modulus):
        if a == 1:
            continue
        k, residue = divmod(a * a, block)
        twist = pow(a, -1, modulus)
        # A^D has only its leading term during this entire calculation.
        denominator = power(unit, -k, modulus)
        on = set()
        for b in representatives(modulus):
            index = b * twist % modulus
            order = modulus * roots[min(index, modulus - index)] - k
            for y in (b, modulus - b):
                first = y * y + block * order
                assert first > 0 and first + block * modulus > target
                if first <= block:
                    on.symmetric_difference_update((first,))
                diff = target - first
                if diff >= 0 and diff % block == 0:
                    hits += (denominator >> (diff // block)) & 1
        assert on == {residue}
        checks += 1
    assert hits == 0
    print("Block, low columns, contributions at target", block, checks, hits)


def leading_rank(n):
    """Choose the raw filtered prefix and reduce the orbit at its largest pole."""
    block = 1 << n
    modulus = block // 2
    pole_orders = {}
    for a in representatives(modulus):
        k, r = divmod(a * a, block)
        if r % 24 == 17 and len(direct(r)) % 2:
            pole_orders[a] = k
    maximum = max(pole_orders.values())
    row = 0
    dimension = modulus // 4
    b = 1
    for i in range(dimension):
        if pole_orders.get(min(b, modulus - b)) == maximum:
            row |= 1 << i
        b = b * 5 % modulus
    doubled = row | (row << dimension)
    mask = (1 << dimension) - 1
    observed = rank((doubled >> i) & mask for i in range(dimension))
    assert observed == dimension
    print(
        "Block, required ones, largest pole, leading rank",
        block,
        len(pole_orders),
        maximum,
        observed,
    )


def witness(n):
    """Lift 17 a bit at a time, then move into the upper half with a square."""
    block = 1 << n
    modulus = block // 2
    b = 1
    for i in range(3, n):
        if (b * b - 17) >> i & 1:
            b += 1 << (i - 1)
    b = min(b, modulus - b)
    assert (b * b - 17) % block == 0 and 0 < b < modulus // 2
    if 4 * b > modulus:
        w = 1
    elif 20 * b < modulus:
        w = modulus // (4 * b) + 1
        while gcd(w, 102) != 1:
            w += 1
    elif 20 * b < 3 * modulus:
        w = 5
    elif 28 * b > 5 * modulus:
        w = 7
    else:
        offset = 6 * b - modulus
        sign = 1 if offset > 0 else -1
        w = modulus // (2 * abs(offset)) + 1
        while (w - sign) % 6 or w % 17 == 0:
            w += 1
    r = 17 * w * w
    a = w * b % modulus
    a = min(a, modulus - a)
    assert gcd(w, 102) == 1 and r < block and r % 24 == 17
    assert a * a % block == r and a > block // 8
    k = a * a // block
    assert k >= block // 64
    assert r != block // 4 + 1 and a >= block // 8 + 3
    assert (modulus // 2 - a) ** 2 - k * block < 0


def certificate():
    gaps = [w for w in range(103) if gcd(w, 102) == 1]
    assert max(y - x for x, y in zip(gaps, gaps[1:] + [103])) <= 6
    assert 17 * (256 // 8 + 6) ** 2 < 256**2
    assert 32 * 9**2 > 50**2
    assert 17 * (256 * 9 + 12 * 50) ** 2 < (256 * 50) ** 2
    # The exceptional residue B/4+1 cannot be a multiple of 17.
    n = L + 6
    assert (pow(2, n - 2, 17) + 1) % 17 == 16
    assert n - 4 == 166_096_403 and n - 6 == L
    assert n == 2 * 83_048_203 + 1
    good = 0
    for depth in range(16, 513):
        if (pow(2, depth - 2, 17) + 1) % 17:
            witness(depth)
            good += 1
    print(
        "Reduced witnesses, target rank exponent, minimum pole exponent",
        good,
        n - 4,
        n - 6,
    )


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    for depth in (5, 6):
        check_trace(depth)
    for depth in (8, 9, 10):
        check_physical(depth)
    for depth in range(8, 15):
        leading_rank(depth)
    certificate()
    print("CPU seconds", round(process_time() - start, 4))
