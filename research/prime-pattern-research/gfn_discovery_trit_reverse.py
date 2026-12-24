"""Signed cubic prefix terminals for the seven nonrotation input fields."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import prod
from random import Random

from gfn_discovery_trit_coset import EXTRA, FIXED, N, R, VARIABLE
from gfn_discovery_trit_narrow_price import clipped, fold, weighted
from gfn_discovery_trits import first, second
from gfn_discovery_trits_price import ordered_cube, root_of_order
from gfn_dither import center


LIMIT = R // 2
WIDE = 1 << 63
SMALL_Q = 576_716_801


def unit(q):
    return R // 8 if q == SMALL_Q else R // 4


def plain(x, q):
    """Use a signed shift, then a low-word multiply-subtract even for |j*q| >= 2^31."""
    assert -LIMIT <= x < LIMIT
    shift = unit(q).bit_length() - 1
    j = ((x >> (shift - 1)) + 1) >> 1
    result = center(x - (j * q % R), R)
    assert result == x - j * q
    return result


def finish(z, q, bias=0):
    """The high word of a signed wide multiply-add. A biased low word can borrow."""
    assert abs(z) < WIDE
    low = center((z % R) * (2 - q) - bias, R)
    numerator = z - q * low
    assert abs(numerator) < WIDE and numerator % R == bias
    result = numerator >> 32
    assert result * R == z - bias - q * low and abs(result) < LIMIT
    return result


def scale(x, root, q):
    return finish(x * center(root * R, q), q)


def radius(raw, q):
    """Bound the finish, including every partial sum below the raw absolute sum."""
    assert raw + q * LIMIT < WIDE
    return (raw + q * LIMIT) // R


def bounds(q, size, full_control=False):
    k = unit(q)
    x = fold(q, LIMIT, k)
    assert clipped(q, LIMIT, k) == x and (q - 1)**2 % (2 * R) == 0
    assert (R - 1) * (q - 2) + q // 2 < WIDE
    wrap = radius((q // 2) * x, q)
    assert max(wrap, x) < LIMIT
    m = size // 2
    # Coefficient h of U^2 has h+1 unwrapped ordered terms. Y*V^2 has h.
    p = [x * ((h + 1) * x + (m - 1 - h) * wrap) for h in range(m)]
    t = [x * (h * x + (m - h) * wrap) for h in range(m)]
    assert max(p) + max(t) < WIDE

    def mix(u, v):
        if q == SMALL_Q:
            # Form g = P+T, then g+2T or g+2P in signed 32 bits.
            return radius(u, q) + 3 * radius(v, q)
        raw = u + 3 * v
        assert raw < WIDE
        if size == 8 and not full_control:
            # The exact divisible numerator subtracts b as well as q*low.
            raw = (raw + 1) // 2 + q // 2
        return radius(raw, q)

    a = [mix(r, s) for r, s in zip(p, t, strict=True)]
    b = [mix(s, r) for r, s in zip(p, t, strict=True)]
    peak = max(a + b)
    assert peak < LIMIT
    dots = []
    for h in range(m):
        for row in (a, b):
            dots.append(sum((x if j <= h else wrap) * y for j, y in enumerate(row)))
    if size == 8:
        # Every preceding folded suffix is allowed anywhere in [-x, x].
        maximum = max(dots) + x * R
        if full_control:
            return maximum + q * LIMIT >= WIDE
        total = radius(maximum, q)
        correction = radius((q // 2) * total, q)
        assert 2 * correction < LIMIT
        joined = 3 * x
    else:
        maximum = sum(dots)
        total = radius(maximum, q)
        correction = radius((q // 2) * total, q)
        tails = [radius(sum(dots[i:]), q) for i in range(1, size)]
        if q == SMALL_Q:
            tails[:2] = [fold(q, y, k) for y in tails[:2]]
            joined = 2 * (max(tails) + correction)
        else:
            corrected = fold(q, correction, k)
            assert max(tails) + corrected < LIMIT
            joined = 2 * max(corrected, fold(q, max(tails) + corrected, k))

    assert joined < LIMIT
    # Feed the original same-type second join, including the plain and weighted arms.
    arm = max(fold(q, joined, k), radius(joined * (q // 2), q))
    assert 2 * arm <= (3 * q + 1) // 2
    assert weighted(q, joined) <= arm
    return x, peak, maximum + q * LIMIT, total, correction, joined, arm


def split(x, twist, q, counts):
    """Reuse the wrapped left-hand side in the square and product."""
    size = len(x)
    m = size // 2
    even, odd = x[::2], x[1::2]
    wraps = [[None] + [scale(v, twist, q) for v in row[1:]] for row in (even, odd)]

    def square(row, wrap, shift):
        result = [0] * m
        for i in range(m):
            for j in range(i + 1):
                h = i + j + shift
                left = wrap[i] if h >= m else row[i]
                result[h % m] += left * row[j] * (2 if i != j else 1)
                assert abs(result[h % m]) < WIDE
        return result

    p = square(even, wraps[0], 0)
    t = square(odd, wraps[1], 1)
    a, b = [], []
    for u, v in zip(p, t, strict=True):
        if q == SMALL_Q:
            u, v = finish(u, q), finish(v, q)
            g = u + v
            a.append(g + 2 * v)
            b.append(g + 2 * u)
        elif size == 4:
            g = u + v
            a.append(finish(g + 2 * v, q))
            b.append(finish(g + 2 * u, q))
        else:
            g = u + v
            mask = center((g % R) << 31, R) >> 31
            bias = mask & (q // 2)
            upper = (g >> 1) + v
            lower = (g >> 1) + u
            a.append(finish(upper, q, bias))
            b.append(finish(lower, q, bias))
            if bias:
                assert (a[-1] - finish(upper, q)) % q
                counts["bias faults"] += 1
            assert (2 * R * a[-1] - u - 3 * v) % q == 0
            assert (2 * R * b[-1] - 3 * u - v) % q == 0
    assert max(map(abs, a + b)) < LIMIT
    return (even, odd), wraps, (a, b)


def reverse(x, beta, base, q, counts):
    size = len(x)
    twist = beta * pow(base, -size, q) % q
    rows, wraps, mixes = split(x, twist, q, counts)
    suffix = [0] * size
    acc = total = 0
    for i in reversed(range(size)):
        h, side = divmod(i, 2)
        suffix[i] = total
        if size == 8:
            acc = total * R
        for j, value in enumerate(mixes[side]):
            left = rows[side] if j <= h else wraps[side]
            acc += left[h - j] * value
            assert abs(acc) < WIDE
        total = finish(acc, q)
        if size == 8 and i:
            total = plain(total, q)

    power = pow(base, size, q)
    correction = scale(total, power * pow(power - beta, -1, q), q)
    if size == 4:
        if q == SMALL_Q:
            suffix[:2] = [plain(t, q) for t in suffix[:2]]
        else:
            correction = plain(correction, q)
    out = [correction - t for t in suffix]
    if size == 4 and q in FIXED:
        out[:-1] = [plain(t, q) for t in out[:-1]]
    return correction, suffix, out


def check_child(x, beta, base, q, part, counts):
    size = len(x)
    correction, suffix, out = reverse(x, beta, base, q, counts)
    original = [v * pow(base, -i, q) % q for i, v in enumerate(x)]
    expected = ordered_cube(original, beta, q)
    factor = 2 if size == 8 and q in FIXED else 1
    scales = [factor * R**2 * pow(part * pow(base, i + 1, q), -1, q) % q
              for i in range(size)]

    def reconstruct(words):
        decoded = [v * s % q for v, s in zip(words, scales, strict=True)]
        return [(base * v - (decoded[i - 1] if i else beta * decoded[-1])) * part % q
                for i, v in enumerate(decoded)]

    assert reconstruct(out) == expected
    if correction % q:
        assert reconstruct([-t for t in suffix]) != expected
        counts["correction faults"] += 1
    if any(v % q for v in suffix[1:]):
        # Retain only the next dot at each position, losing its incoming tail.
        damaged = [v + t for v, t in zip(out[:-1], suffix[1:], strict=True)] + [out[-1]]
        assert reconstruct(damaged) != expected
        counts["suffix faults"] += 1
    counts["children"] += 1
    counts["coefficients"] += size
    return correction, suffix, out


def samples(size, q, x, rng):
    yield from product((-x, x), repeat=size)
    for _ in range(128):
        yield tuple(rng.randint(-x, x) for _ in range(size))
    raw = {-LIMIT, -1, 0, 1, LIMIT - 1}
    k = unit(q)
    for j in range(-LIMIT // k, LIMIT // k + 1):
        for offset in (-1, 0, 1):
            v = j * k + k // 2 + offset
            if -LIMIT <= v < LIMIT:
                raw.add(v)
    for value in sorted(raw):
        yield (plain(value, q),) * size


def cases(q, size, plans, rng, limits):
    x, *_, bound, arm = limits
    counts = Counter()
    order = 2 * N // size
    root = root_of_order(q, order)
    for plan in plans:
        base = plan.radix
        rotations = tuple(p for p in VARIABLE if base % p == 0)
        assert len(rotations) == 5
        part = prod(rotations + EXTRA) // q
        for exponent in (3, 31):
            beta = pow(root, exponent, q)
            for data in samples(size, q, x, rng):
                assert max(map(abs, data)) <= x
                c, t, a = check_child(data, beta, base, q, part, counts)
                d, u, b = check_child(data[::-1], -beta, base, q, part, counts)
                for sign in (-1, 1):
                    expected = [s + sign * r for s, r in zip(a, b, strict=True)]
                    joined = expected
                    if size == 8:
                        joined_c = plain(c + sign * d, q)
                        joined = [joined_c - s - sign * r for s, r in zip(t, u, strict=True)]
                    assert max(map(abs, joined)) <= bound
                    assert all((z - v) % q == 0 for z, v in zip(joined, expected, strict=True))
                    if sign == 1:
                        result = [plain(v, q) for v in joined]
                    else:
                        result = [scale(v, pow(beta, -1, q), q) for v in joined]
                    assert max(map(abs, result)) <= arm
                    multiplier = beta if sign == -1 else 1
                    assert all((z * multiplier - v) % q == 0
                               for z, v in zip(result, expected, strict=True))
                    counts["joins"] += 1
    assert counts["correction faults"] and counts["suffix faults"]
    if q in FIXED and size == 8:
        assert counts["bias faults"] > 0
    return counts


def saving(q, size):
    # Charge the original sibling join on every word, even when both tails vanish.
    old = Fraction(2 * size - 1, 2) + size
    if size == 8:
        new = Fraction(size, 2) + size
        if q in FIXED:
            new += Fraction(size, 4)  # one mask AND per pair at half price
    else:
        new = Fraction(size - 1, 2) + (2 if q == SMALL_Q else size)
    assert new < old
    return (old - new) / size


def main():
    assert N == 2**21 and R == 2**32 and EXTRA == FIXED + (SMALL_Q,)
    rng = Random(20261223317)
    plans = (first(), second())
    total = Counter()
    rejected = []
    for q, size in product(EXTRA, (4, 8)):
        if (q - 1) % (2 * N // size):
            continue
        if q in FIXED and size == 8 and bounds(q, size, full_control=True):
            rejected.append(q)
        limits = bounds(q, size)
        result = cases(q, size, plans, rng, limits)
        total.update(result)
        print("q D, bounds, saving, checks", q, size, limits, saving(q, size), dict(result))
    assert len(rejected) == 5
    print("Uncertified full-scale octets", rejected)
    print("Totals", dict(total))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with interval checks enabled")
    main()
