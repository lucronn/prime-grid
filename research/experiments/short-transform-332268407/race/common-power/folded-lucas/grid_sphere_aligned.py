"""A single weighted two-square coefficient with 197 million shared low bits."""

from math import isqrt
from time import process_time

import gmpy2 as gp
from flint import arb, ctx

from grid_inspector_mersenne_arcscan import near
from grid_sphere_bucket import odd_root
from grid_sphere_plain import digest, wheel_product
from proth_diffusion_pascalcode import alphabet, archive_buckets, tags

HEIGHT = 197_000_000
EXPONENT = 110_730_970
RESIDUE_BITS = HEIGHT + 3 - EXPONENT
START_BITS = 123_095_448
WIDTH = 8_109_103
LIMIT = 1 << 23
LOW = 332_192_814
HIGH = 332_192_840
FIELD = alphabet(24)
SEED = 20261224


def draw(wheel, s, h, length, below):
    """Return the first candidate and the step, for the prescribed uniform draws."""
    size = 1 << (h + 3 - s)
    c = pow((wheel << s) % 3, -1, 3)
    base = 1 + ((wheel * (c + 3 * below(size))) << s)
    common = (3 * wheel) << (h + 3)
    origin = length // 2 + below(length // 2)
    slope = length + below(length)
    return base + common * origin, common * slope


def bounds():
    ctx.prec = 160
    logtwo = arb(2).log()
    count, lower, upper = wheel_product(LIMIT)
    assert lower > arb("28.3950646877") and upper < arb("28.3950646982")
    assert WIDTH < LIMIT and HIGH < 3 * EXPONENT - 1
    assert LOW * logtwo > 100_000_000 * arb(10).log()
    assert 2 * START_BITS + RESIDUE_BITS > HIGH + 2 * (81 + 100000)
    assert 2 * (RESIDUE_BITS + START_BITS - 1) > HIGH + 400
    assert 2 * WIDTH + 1 < 1 << 24
    p = arb("28.3950646877") / (HIGH * logtwo)
    q = arb("28.3950646982") / (LOW * logtwo)
    assert WIDTH * q < 1
    clean = WIDTH * p * (1 - (WIDTH - 1) * q / 2)
    two = arb(2)
    tail = 2 * arb("1.25506") / (LIMIT * arb(LIMIT).log()) - arb(count - 1) / LIMIT**2
    assert tail < arb("1.076e-8")
    loss = WIDTH * (arb("28.3950646982") * tail / ((LOW - 161) * logtwo) + two**-80)
    net = clean - loss - two**-100
    print("Prime term, square charge, selection floor", clean, loss, net)
    assert net > arb(".5000000115")
    # Dyadic lift and rank after inserting one unary sequence.
    bits = HEIGHT + 3
    lift = (bits + 1) // 2
    slope_bits = bits - lift - 1
    assert slope_bits == 98_500_000 and lift == 98_500_002
    assert HIGH // 2 - lift + 2 < slope_bits
    assert 2 * (HIGH // 2 - lift + 1) - slope_bits + lift - 2 + 2 <= 135192840
    assert 2**60 > 6 * (slope_bits + 1) ** 2
    assert LOW + 22 - 4 - HEIGHT >= 135192832
    # A permutation submatrix after the wheel and the common binary residue.
    z_bits = HIGH // 2 - 3 - lift
    assert z_bits == 67596415
    assert 2 * (z_bits - 12097363 - 2) - slope_bits > 10000000
    assert 2 * z_bits - 12097363 - 7 >= 123095460
    assert upper / 3 < 10
    assert 2 * (HIGH // 2 - 3) > LOW + 1


def full():
    start = process_time()
    wheel = gp.primorial(LIMIT) // 6
    assert wheel % 3 == 2 and wheel.bit_length() == 12097363
    assert (wheel >> (wheel.bit_length() - 54)) == 15619630081786591
    common = (3 * wheel) << (HEIGHT + 3)
    length = gp.mpz(1) << START_BITS
    assert common * length // 2 > 1 << LOW
    assert common * length * (2 * WIDTH + 1) < 1 << HIGH
    assert common * length * (WIDTH - 1) > 1 << (HIGH - 2)
    state = gp.random_state(SEED)
    first, step = draw(
        wheel, EXPONENT, HEIGHT, length, lambda n: gp.mpz_random(state, n)
    )
    last = first + step * (WIDTH - 1)
    assert 0 < first < step and first % 24 == 17 and not step % 24
    assert first % wheel == 1 and step % wheel == 0
    assert (first - 1) % (1 << EXPONENT) == 0 and last < 1 << HIGH
    target = (last - 1) // 8
    gap = step // 8
    assert target // gap == WIDTH - 1 and gp.bit_scan1(gap) >= HEIGHT
    print(
        "First, last, target bits and trailing zeros in gap",
        first.bit_length(),
        last.bit_length(),
        target.bit_length(),
        gp.bit_scan1(gap),
    )
    print("Digests of first, step, target", digest(first), digest(step), digest(target))
    # All y divisible by 2^ceil(bits/2) have the same possible signed x.
    modulus = gp.mpz(1) << (HEIGHT + 3)
    delta = (first - 1) % modulus
    assert 2 * EXPONENT >= HEIGHT + 5
    root = 1 + delta // 2
    assert (root * root - first) % modulus == 0
    nearest = min(root, modulus // 2 - root)
    assert nearest**2 > last
    print(
        "Nearest common root bits and full-size setup CPU",
        nearest.bit_length(),
        process_time() - start,
    )


def bases(first, h):
    """Residue b of the even coordinate, signed odd root, linear lift slope."""
    bits = h + 3
    side = 1 << ((bits + 1) // 2)
    period = 1 << (bits - 1)
    modulus = period // side
    for b in range(0, side, 4):
        root = odd_root((first - b * b) % (2 * period), bits)
        if root % 4 != 1:
            root = period - root
        slope = -b * pow(root, -1, modulus) % modulus
        yield b, root, slope


def marks(first, step, length, h):
    """Stream only low-residue matches into the short binary mark array."""
    if not (
        h >= 4
        and first > 0
        and first % 24 == 17
        and step > 0
        and step % 24 == 0
        and step % (1 << (h + 3)) == 0
        and length > 0
    ):
        raise ValueError("Invalid dyadic prime progression")
    last = first + step * (length - 1)
    side = 1 << ((h + 4) // 2)
    modulus = (1 << (h + 2)) // side
    bound = isqrt(last) // side + 1
    bits = gp.xmpz()
    visits = hits = 0
    for b, root, slope in bases(first, h):
        start, residue = divmod(root, side)
        for t in near(bound, modulus, slope, start, bound):
            y = b + side * t
            low = (start + slope * t + bound) % modulus - bound
            for j in range(low, bound, modulus):
                visits += 1
                x = residue + side * j
                index, rem = divmod(x * x + y * y - first, step)
                if rem == 0 and 0 <= index < length:
                    bits[index] = not bits[index]
                    hits += 1
    return gp.mpz(bits), visits, hits


def word(bits, length):
    """Remainder of the reversed mark polynomial modulo the field polynomial."""
    if not 0 <= bits < 1 << length:
        raise ValueError("Marks extend past the line")
    reverse = gp.mpz(0)
    if bits:
        # Reverse bytes and bits, retaining padding only at the high end.
        table = bytes(int(f"{i:08b}"[::-1], 2) for i in range(256))
        data = bits.to_bytes((length + 7) // 8, "little").translate(table)
        reverse = gp.mpz.from_bytes(data, "big") >> (-length % 8)
    alpha = FIELD.gen()
    for j in reversed(range(6, length.bit_length())):
        split = 1 << j
        high = reverse >> split
        reverse &= (gp.mpz(1) << split) - 1
        for k, coefficient in enumerate((alpha**split).to_list()):
            if coefficient:
                reverse ^= high << k
    # A fold can raise the degree by 47, so the remaining tail is short.
    answer = FIELD.zero()
    for j in reversed(range(reverse.bit_length())):
        answer = alpha * answer + int(reverse[j])
    return answer


def locations(words, length):
    """Exclude tags outside the requested interval, including invalid pairs."""
    if not 1 <= length <= (1 << 24) + 1:
        raise ValueError("Tags must be distinct")
    if length < 4096:
        positions = {FIELD.gen() ** j: length - 1 - j for j in range(length)}
        result = []
        for value in words:
            roots = tags(FIELD, 24, value)
            if all(x in positions for x in roots):
                result.append(tuple(sorted(positions[x] for x in roots)))
            else:
                result.append(())
        return result
    result = []
    for candidate in archive_buckets(FIELD, 24, words):
        if not candidate or max(candidate) >= length:
            result.append(())
        else:
            result.append(tuple(sorted(length - 1 - j for j in candidate)))
    return result


if __name__ == "__main__":
    bounds()
    full()
