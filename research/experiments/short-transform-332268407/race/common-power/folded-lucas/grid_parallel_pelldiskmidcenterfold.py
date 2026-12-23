"""Check centered quadratic carry classes and the small-polynomial obstruction."""

from math import isqrt

from flint import ctx, fmpz

from grid_parallel_pelldiskmidcenter import Q, label
from grid_parallel_pelldiskmidnine import SIZE, literal


def norm(z, j):
    d = 27 + 50 * j
    n, rem = divmod(z * z + (d * d - 10) * z + 25, 25)
    assert not rem
    return n


def g(u):
    return 16 * u * u + 11 * u


def h(v):
    return 2 * v * v + v


def folded(poly, interval, period):
    result = set()
    for i in interval:
        result.symmetric_difference_update((poly(i) % period,))
    return result


def multiply(first, second, period):
    result = set()
    for a in first:
        for b in second:
            result.symmetric_difference_update(((a + b) % period,))
    return result


def cycles():
    """Compare all coefficients, including the full-period correction at x=0."""
    tests = addresses = 0
    for q in range(9, 15):
        width = 1 << (q - 6)
        for s in range(6, q - 1):
            small = 1 << (s - 6)
            for sign in (1, -1):
                odd = (1 << (q - s)) - sign
                for factor in (1, 5):
                    if odd % factor:
                        continue
                    m = odd // factor
                    period = 2 * small * m
                    left = folded(g, range(-width, width), period)
                    right = folded(h, range(-4 * width, 4 * width), period)
                    small_left = folded(g, range(-small, small), period)
                    small_right = folded(h, range(-4 * small, 4 * small), period)
                    shift = {(i + period // 2) % period for i in small_left}
                    fixed = {
                        g(u) % period for u in range(period) if (32 * u + 11) % m == 0
                    }
                    assert left == shift ^ fixed and right == small_right
                    direct = multiply(left, right, period)
                    reduced = multiply(shift, small_right, period) ^ multiply(
                        fixed, small_right, period
                    )
                    assert direct == reduced
                    tests += 1
                    addresses += period
    print("Full cyclic products and addresses", tests, addresses)


def times(a, b):
    x, y = a
    u, v = b
    return x * u - 2 * y * v, x * v + y * u


def odd_pairs(n):
    """Enumerate odd pairs for the reduced positive norms, all below 2^56."""
    assert 0 < n < 1 << 56 and n % 64 == 1
    coords = {(1, 0)}
    for p, e in fmpz(n).factor():
        p = int(p)
        if p % 8 in (5, 7):
            if e % 2:
                return set()
            coords = {times(z, (p ** (e // 2), 0)) for z in coords}
            continue
        # Cornacchia for the split prime in Z[sqrt(-2)].
        root = int(fmpz(-2).sqrtmod(p))
        a, b = p, min(root, p - root)
        while b * b > p:
            a, b = b, a % b
        y = isqrt((p - b * b) // 2)
        assert b * b + 2 * y * y == p
        for _ in range(e):
            coords = {times(z, (b, w)) for z in coords for w in (y, -y)}
    pairs = {(abs(x), abs(v) // 2) for x, v in coords if v % 4 == 2}
    assert all(x * x + 8 * y * y == n and x % 32 in (11, 21) for x, y in pairs)
    return pairs


def folded_hits(q, s, sign):
    """Read the entire carry vector using its only possibly nonzero class."""
    width = 1 << s
    assert pow(2, q - s, 25) == sign % 25
    assert q - s >= max(2 * s + 10, s + 72)
    hits = []
    prime_hits = 0
    for j in range(SIZE):
        n = norm(sign * width, j)
        if n < 0 or 4 * n >= 3 * width * width:
            break
        pairs = odd_pairs(n)
        if s <= 18:
            assert len(pairs) % 2 == literal(n)[0]
        if sum(x < width // 2 and y < width // 4 for x, y in pairs) % 2:
            hits.append(j)
            prime_hits += int(fmpz(n).is_prime())
    print(
        "s, sign, tested, hits, reduced prime hits, index sum",
        s,
        sign,
        j,
        len(hits),
        prime_hits,
        sum(hits),
    )
    return hits


def alias():
    # q=108 permits direct period arithmetic and the same reduced norm as at Q.
    s = 28
    j = 68
    n = norm(1 << s, j)
    assert n == 3_008_407_426_564_097 and fmpz(n).is_prime()
    assert odd_pairs(n) == {(52_755_627, 5_306_261)}
    q = 108
    full = label(1 << (q // 2), j)
    period = ((1 << (q - s)) - 1) // 25
    quo, rem = divmod(full - n, 64 * period)
    assert not rem and (quo & -quo) == 1 << (s - 6)
    assert (full - n) % (64 * 25 * period) != 0
    p = 229
    residue = norm(pow(2, Q, 25 * p * p), j) % (p * p)
    assert fmpz(p).is_prime() and p % 8 == 5 and residue == 31 * p
    print("False hit j, reduced norm, inert prime, residue", j, n, p, residue)


def energy(value, base):
    total = 0
    while value:
        value, digit = divmod(value + base // 2, base)
        total += (digit - base // 2) ** 2
    return total


def carry_checks():
    """Check the low digits on actual odd pairs at exponent 28."""
    count = cuts = 0
    for j in range(128):
        d = 27 + 50 * j
        for x, y in odd_pairs(label(1 << 14, j)):
            x, y = 5 * x, 5 * y
            for m in (1, 2, 4, 7):
                base = 1 << (28 // m)
                assert energy(x, base) + 8 * energy(y, base) + d * d + 16 >= base
            for k in range(5, 29):
                modulus = 1 << k
                a = (x + modulus // 2) % modulus - modulus // 2
                b = (y + modulus // 2) % modulus - modulus // 2
                carry, rem = divmod(a * a + 8 * b * b - 25, modulus)
                assert carry >= 1 and not rem
                cuts += 1
            count += 1
    print("Odd pairs and positive carries", count, cuts)


def bounds():
    last = 27 + 50 * (SIZE - 1)
    assert last < 1 << 33 and last**2 + 16 < 1 << 66
    assert pow(2, Q, 25) == 6
    end = (Q - 10) // 3
    assert end == 55_365_466 and Q - end >= max(2 * end + 10, end + 72)
    assert Q // 2 - 66 * (1 << 20) == 13_842_188
    assert (Q // 2 - 66 - 4) // 2 == 41_524_067
    print("Last shift and low carry bits", end, end - 5)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    cycles()
    bounds()
    carry_checks()
    assert not folded_hits(Q, 8, 1)
    assert not folded_hits(Q, 18, -1)
    hits = folded_hits(Q, 28, 1)
    assert len(hits) == 167 and sum(hits) == 112590 and 68 in hits
    alias()
