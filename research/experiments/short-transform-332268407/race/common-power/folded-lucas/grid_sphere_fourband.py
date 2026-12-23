"""Read an entire dyadic direction in the prime-address panel."""

from time import process_time

import gmpy2 as gp
from flint import fmpz

from grid_sphere_four import DEPTH, M, S, Y, Z, encode, obstructions, panel
from grid_sphere_plain import digest
from grid_sphere_window import combine, primes

DEPTH_BITS = 83_048_212
WITNESS_ADDRESS = 960_017
ONE = gp.mpz(1)


def odd_sqrt(n, bits):
    """One square root of an odd square mod 2^bits, congruent to one mod 4."""
    assert bits >= 3 and n % 8 == 1
    if n == 1:
        return ONE
    delta = n - 1
    low = gp.bit_scan1(delta)
    if 3 * low - 4 >= bits:
        # At a sparse endpoint the cubic and quartic errors already vanish.
        small = gp.f_mod_2exp(delta >> low, max(0, bits + 3 - 2 * low))
        return gp.f_mod_2exp(
            1 + delta // 2 - (small * small << (2 * low - 3)), bits - 1
        )
    inv = ONE
    precision = 3
    while precision < bits:
        precision = min(bits, 2 * precision - 2)
        a = gp.f_mod_2exp(n, precision)
        diff = gp.f_mod_2exp(3 - a * gp.f_mod_2exp(inv * inv, precision), precision)
        inv = gp.f_mod_2exp(inv * (diff >> 1), precision - 1)
    return gp.f_mod_2exp(n * inv, bits - 1)


def squares(n, bits):
    """Disjoint residue classes w^2 = n mod 2^bits, including zero and singular n."""
    if not n:
        yield 0, ONE << ((bits + 1) // 2)
        return
    order = gp.bit_scan1(n)
    if order % 2:
        return
    shift = order // 2
    k = bits - order
    unit = n >> order
    if unit % (1 << min(k, 3)) != 1:
        return
    if k <= 2:
        yield ONE << shift, ONE << (shift + 1)
        return
    root = odd_sqrt(unit, k) << shift
    stride = ONE << (k - 1 + shift)
    yield root, stride
    yield stride - root, stride


def direction(b, m, z, g, keep):
    """Return signed x=1 mod 4, y>0 with 2^g dividing -4x-3y, over all kept r."""
    radius_bits = (m + z.bit_length() + 1) // 2
    bound = 5 * (ONE << radius_bits)
    if not (g >= 3 and m > 2 * g and 2 * bound < ONE << (2 * g - 1)):
        raise ValueError("Need a single centered first projection and a residual bit")
    if not (0 < b < ONE << m and gp.f_mod_2exp(b - 1, g + 1) == 0):
        raise ValueError("Position is outside the linear square-root range")
    half = ONE << (2 * g - 2)
    v = (
        gp.f_mod_2exp(5 + 5 * (gp.f_mod_2exp(b - 1, 2 * g) >> 1) + half, 2 * g - 1)
        - half
    )
    if abs(v) >= bound:
        return []
    rem = 25 * b - v * v
    assert not gp.f_mod_2exp(rem, 2 * g)
    length = m - 2 * g
    offset = rem >> (2 * g)
    delta = gp.f_mod_2exp(offset, length)
    limit = (bound - 1) >> g
    result = []
    for root, stride in squares(delta, length):
        w = (root + limit) % stride - limit
        if w > limit:
            continue
        # All possible addresses on this progression by second differences.
        value = (w * w - offset) >> length
        diff = (stride * (2 * w + stride)) >> length
        second = (2 * stride * stride) >> length
        while w <= limit:
            if 0 <= value < 25 * z and value % 25 == 0:
                address = z - int(value // 25)
                if address in keep:
                    t = w << g
                    x, rx = divmod(-3 * v - 4 * t, 25)
                    y, ry = divmod(4 * v - 3 * t, 25)
                    if not rx and not ry and y > 0 and x % 4 == 1 and y % 4 == 0:
                        result.append((address, x, y))
            value += diff
            diff += second
            w += stride
    return sorted(result)


def local_pair(target, p, modulus):
    """Solve one small nonsingular two-square congruence with a unit y."""
    x = 0
    while True:
        square = (target - x * x) % p
        if pow(square, (p - 1) // 2, p) == 1:
            break
        x += 1
    y = int(fmpz(square).sqrtmod(p))
    power = p
    while power < modulus:
        power = min(modulus, power * power)
        y = (y + (target - x * x - y * y) * pow(2 * y, -1, power)) % power
    assert (x * x + y * y - target) % modulus == 0
    return x, y


def odd_coordinates(r, excluded, odd, g):
    """CRT for V=-3x+4y and w=(-4x-3y)/2^g at a live address."""
    horizontal, vertical = [], []

    def append(p, modulus, target):
        x, y = local_pair(target, p, modulus)
        horizontal.append((gp.mpz((-3 * x + 4 * y) % modulus), gp.mpz(modulus)))
        vertical.append((gp.mpz((-4 * x - 3 * y) % modulus), gp.mpz(modulus)))

    # Work in coordinates divided by 2^((M-1)/2). Two extra powers of five
    # preserve every required residue after undoing the rotation.
    for p in map(int, primes(Y)[1:]):
        modulus = p
        while modulus <= Z:
            modulus *= p
        if p == 5:
            modulus *= 25
        append(p, modulus, -2 * r)
    ternary = 3 ** (DEPTH + 1)
    append(3, ternary, (3**DEPTH * pow(2, 1 - M, ternary) - 2 * r) % ternary)
    for index, p in excluded.items():
        append(p, p * p, p * pow(2, 1 - M, p) + 2 * (index - r))
    v, base = combine(horizontal)
    w, other = combine(vertical)
    assert base == other == 25 * odd
    half = (M - 1) // 2
    return v * gp.powmod(2, half, base) % base, w * gp.powmod(2, half - g, base) % base


def near(target, residue, odd, shift, low):
    """Round down in the intersection of two prescribed congruence classes."""
    start = (((target - low) >> shift) << shift) + low
    return start - (((start - residue) * gp.powmod(2, -shift, odd) % odd) << shift)


def planted(odd, excluded, g):
    """Construct one legal panel with a known nonempty band for an end-to-end test."""
    r = WITNESS_ADDRESS
    assert Y < r <= Z and r % 12 == 5 and fmpz(r).is_prime()
    v0, w0 = odd_coordinates(r, excluded, odd, g)
    center = gp.isqrt((16 * (Z - r) + 9) << 124) << ((M - 1) // 2 - 64)
    v = near(7 * center, v0, 25 * odd, S - 1, 5)
    w = near(center >> g, w0, 25 * odd, 60_000_000, 1)
    t = w << g
    x, rx = divmod(-3 * v - 4 * t, 25)
    y, ry = divmod(4 * v - 3 * t, 25)
    assert not rx and not ry and x % 4 == 1 and y > 0 and y % 4 == 0
    return r, x, y


def check_point(first, odd, length_bits, point, keep):
    r, x, y = point
    n = x * x + y * y
    b = n - (gp.mpz(Z - r) << M)
    assert first <= b < first + (odd << (S + length_bits))
    assert not gp.f_mod_2exp(b - first, S) and not ((b - first) >> S) % odd
    assert n % 24 == 17 and n.bit_length() == 332_192_838
    assert gp.bit_scan1(-4 * x - 3 * y) == DEPTH_BITS
    del n
    start = process_time()
    found = direction(b, M, Z, DEPTH_BITS, keep)
    assert found == [point]
    print("Constructed matches, reader CPU", len(found), process_time() - start)
    print("Digests of B, |x| and y", digest(b), digest(abs(x)), digest(y))


def full():
    start = process_time()
    excluded = obstructions()
    first, odd, length = encode(excluded)
    ps = primes(Z)
    keep = set(map(int, ps[(ps > Y) & (ps % 12 == 5)]))
    del ps
    g = DEPTH_BITS
    state = gp.random_state(20261228)
    fresh = panel(first, odd, length, lambda count: gp.mpz_random(state, count))
    fresh_time = process_time()
    result = direction(fresh, M, Z, g, keep)
    print("Fresh matches, reader CPU", len(result), process_time() - fresh_time)
    del fresh
    point = planted(odd, excluded, g)
    print(
        "Address and coordinate lengths",
        point[0],
        point[1].bit_length(),
        point[2].bit_length(),
    )
    check_point(first, odd, length, point, keep)
    # Move inside a full square of admissible pairs, removing the sparse root.
    random = gp.random_state(20261229)
    step = odd << (S - 1)
    r, x, y = point
    x += step * gp.mpz_urandomb(random, 52_300_000)
    y += step * gp.mpz_urandomb(random, 52_300_000)
    assert gp.bit_scan1(((-4 * x - 3 * y) >> g) - 1) < 32_000_000
    check_point(first, odd, length, (r, x, y), keep)
    print("Total CPU", process_time() - start)


if __name__ == "__main__":
    full()
