"""One power-of-three order certificate for a complete quadratic prime search."""

from math import isqrt
from time import process_time

import gmpy2 as gmp
import numpy as np
from flint import arb, ctx, fmpz

from proth_diffusion_pascalarc import near_count

K = 104_795_193
GAP = 16
S = K - GAP
F = (2 * K + 2) // 3 + 8
EXTRA = 64
SCALE = 1 << 96
COUNT = 68_062_842


def lift(exponent):
    """Odd representative of the two roots of 2r²+1, by doubling precision."""
    if exponent == 1:
        return gmp.mpz(1), gmp.mpz(3)
    root, modulus = lift((exponent + 1) // 2)
    secondary = modulus // 3 if exponent % 2 else modulus
    quotient = gmp.divexact(2 * root**2 + 1, modulus)
    digit = (root * quotient) % secondary
    if digit % 2:
        digit += secondary
    root += modulus * (digit // 2)
    modulus *= secondary
    if root % 2 == 0:
        root = modulus - root
    return root, modulus


def pass_order(n, w, f, extra):
    """The caller must first establish the product exclusion for its entire grid."""
    x = pow(w, 3 ** (f - 1), n)
    return x != 1 and pow(x, 3 ** (extra + 1), n) == 1


def guard(r, c, s, f, k, left, right):
    """Upper bound the number of starts admitting a sum of short multipliers."""
    assert 2 * f > s >= f and 3 * f > 2 * k + 2
    modulus = gmp.mpz(3) ** (2 * f - s)
    slope = int(((8 * r % modulus) << 96) // modulus)
    offset = int(((c % modulus) << 96) // modulus)
    radius = (6 * SCALE) // 3 ** (3 * f - 2 * k) + 2 + max(abs(left), abs(right))

    def count(bound):
        return near_count(right - left + 1, SCALE, slope, offset + left * slope, bound)

    assert count(radius) == 0
    low, high = radius, SCALE // 2 - 1
    assert count(high) > 0
    while high - low > 1:
        middle = (high + low) // 2
        if count(middle):
            high = middle
        else:
            low = middle
    return slope, offset, radius, high


def small_sums(left, right, modulus, slope, offset, radius):
    """Return all (j,v) with v = offset+slope*j modulo modulus and |v|<=radius."""
    assert 0 <= 2 * radius < modulus < 1 << 44
    assert (abs(slope) * max(abs(left), abs(right)) + abs(offset)) < 1 << 63
    stride = isqrt(right - left + 1) + 1
    block = np.arange(stride, dtype=np.int64)
    values = block * (slope % modulus) % modulus
    ordered = np.argsort(values)
    sorted_values = values[ordered]
    # Translate each block into the sorted first block, allowing one wrap each way.
    turns = np.arange(left, right + 1, stride, dtype=np.int64)
    centers = (-offset - slope * turns) % modulus
    centers = np.concatenate((centers - modulus, centers, centers + modulus))
    lo = np.searchsorted(sorted_values, centers - radius)
    hi = np.searchsorted(sorted_values, centers + radius, side="right")
    lengths = hi - lo
    groups = np.repeat(np.arange(len(centers)), lengths)
    indices = np.arange(len(groups)) + (hi - np.cumsum(lengths))[groups]
    labels = turns[groups % len(turns)] + ordered[indices]
    valid = labels <= right
    v = sorted_values[indices] - centers[groups]
    return labels[valid], v[valid]


def clear_tail(r, c, d, left, right):
    """Eliminate every square pair in the target row with a very long final run."""
    depth = (S + 21) // 2
    modulus = 3 ** (2 * depth - S)
    assert modulus == 3**21
    radius = (isqrt(5 * 9**GAP) + 2) // 2
    slope = int((-2 * r) % modulus)
    offset = int((-c * pow(4, -1, modulus)) % modulus)
    labels, shifts = small_sums(left, right, modulus, slope, offset, radius)
    assert len(labels) == near_count(
        right - left + 1, modulus, slope, offset + left * slope, radius
    )
    assert np.all(np.abs(shifts) <= radius)
    assert not np.any((offset + slope * labels - shifts) % modulus)
    assert len(np.unique(labels)) == len(labels)
    print(
        "Trailing y valuation, modulus, radius, slope, offset, pairs",
        depth,
        modulus,
        radius,
        slope,
        offset,
        len(labels),
    )
    for p in range(7, 400, 2):
        if not fmpz(p).is_prime():
            continue
        x = (1 + 2 * shifts * int(d % p)) % p
        t = (int(r % p) + 2 * labels * int(d % p)) % p
        residue = (5 * pow(9, K, p) - x * x - 2 * t * t) * ((p + 1) // 2) % p
        square = np.zeros(p, dtype=bool)
        square[np.arange(p) ** 2 % p] = True
        possible = square[residue]
        labels = labels[possible]
        shifts = shifts[possible]
        if not len(labels):
            print("All pairs excluded through", p)
            return
    raise ArithmeticError("Unresolved square arguments")


def controls():
    """Check Hensel roots, signed labels, and the certificate including failed bases."""
    for depth in range(1, 50):
        r, d = lift(depth)
        assert d == 3**depth and 0 < r < d and r % 2 == 1 and (2 * r**2 + 1) % d == 0
        if depth < 9:
            assert [r] == [t for t in range(1, int(d), 2) if (2 * t * t + 1) % d == 0]
    labels = primes = failed = 0
    for modulus in (9, 27, 81):
        for slope in range(modulus):
            radius = modulus // 5
            js, vs = small_sums(-119, 117, modulus, slope, 7, radius)
            expected = [
                (i, (7 + i * slope + radius) % modulus - radius)
                for i in range(-119, 118)
                if (7 + i * slope + radius) % modulus <= 2 * radius
            ]
            assert sorted(zip(js, vs, strict=True)) == expected
    for k in range(13, 21):
        s = k - 2
        r, d = map(int, lift(s))
        f = s - 1
        limit = isqrt((5 * 9**k) // 2)
        left = -((limit + r) // (2 * d))
        right = (limit - r) // (2 * d)
        for j in range(left, right + 1):
            t = abs(r + 2 * j * d)
            n = 5 * 9**k - 2 * t * t
            assert n > 0 and n % 8 == 3 and n % d == 1
            divisor = 3**f
            # Exhaust the possible sums for the small family using the exact discriminant.
            total, product = (
                (n - 1) // divisor % divisor,
                (n - 1) // (divisor * divisor),
            )
            assert n < divisor**3 // 2
            disc = total**2 - 4 * product
            if product and disc >= 0 and isqrt(disc) ** 2 == disc:
                assert not fmpz(n).is_prime()
                continue
            actual = bool(fmpz(n).is_prime())
            accepted = False
            for base in range(2, 50):
                w = pow(base, (n - 1) // d, n)
                if pass_order(n, w, f, 1):
                    accepted = True
                    break
                failed += int(actual)
            assert accepted == actual
            labels += 1
            primes += actual
    assert primes and failed
    print(
        "Certificate controls, primes, inconclusive prime bases", labels, primes, failed
    )


def full():
    start = process_time()
    r, d = lift(S)
    built = process_time()
    square = 2 * r**2 + 1
    c = gmp.divexact(square, d)
    assert c * d == square and d == gmp.mpz(3) ** S and 0 < r < d and r % 2 == 1
    del square
    assert S >= F + EXTRA
    ratio = int((r << 96) // d)
    verified = process_time()
    ctx.prec = 192
    lower = arb(ratio) / SCALE
    upper = arb(ratio + 1) / SCALE
    reach = 3**GAP * (arb(5) / 2).sqrt()
    left = -int(((reach + lower) / 2).floor().unique_fmpz())
    right = int(((reach - upper) / 2).floor().unique_fmpz())
    assert -2 * (left - 1) - upper > reach and 2 * (right + 1) + lower > reach
    step_max = max(-2 * left - lower, 2 * right + upper)
    digit_floor = 2 * S * arb(3).log() + (5 * 9**GAP - 2 * step_max**2).log()
    digit_ceiling = 2 * K * arb(3).log() + arb(5).log()
    assert digit_floor > 100_000_020 * arb(10).log()
    assert digit_ceiling < 100_000_029 * arb(10).log()
    count = right - left + 1
    assert count == COUNT
    index = (-int(r % 5) * pow(int(2 * d % 5), -1, 5) - left) % 5
    blocked = (count + 4 - index) // 5
    assert count - blocked == 54_450_274
    print(
        "Root and modulus bits, scaled root floor, residues mod 5",
        r.bit_length(),
        d.bit_length(),
        ratio,
        int(r % 5),
        int(d % 5),
    )
    print(
        "Signed endpoints, labels, multiples of five, rest",
        left,
        right,
        count,
        blocked,
        count - blocked,
    )
    print(
        "Decimal logarithm bounds",
        digit_floor / arb(10).log(),
        digit_ceiling / arb(10).log(),
    )
    print(
        "Small multiplier guard: slope, offset, excluded radius, minimum",
        *guard(r, c, S, F, K, left, right),
    )
    print(
        "Order depth, extra, bits for supplied proof",
        F,
        EXTRA,
        (gmp.mpz(3) ** (F + EXTRA)).bit_length(),
    )
    print(
        "CPU lift, verify, grid and guard",
        built - start,
        verified - built,
        process_time() - verified,
    )
    before = process_time()
    clear_tail(r, c, d, left, right)
    print("CPU for square exclusions", process_time() - before)


if __name__ == "__main__":
    ctx.threads = 1
    controls()
    full()
