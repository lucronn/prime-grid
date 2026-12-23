"""Construct the midpoint seed from a shorter binary table and verify its finite degree."""

from math import isqrt
from statistics import median
from time import process_time

from flint import ctx, nmod_poly

from grid_parallel_pelldisk import M
from grid_parallel_pelldiskendpoint import polynomial, substitute
from grid_parallel_pelldisklog import series
from grid_parallel_pelldisklowlog import direct_masks, next_multiplier
from grid_parallel_pelldisklowrank import gray
from grid_parallel_pelldiskmid import WIDTH
from grid_parallel_pelldiskmidseries import primary
from grid_parallel_pelldiskmix import coefficients
from grid_parallel_pelldiskpairs import split
from grid_parallel_pelldiskprune import least_root
from grid_parallel_pelldiskstride import ordinary


def multipliers(depth, length):
    """Construct just the B_i that begin strictly below the working precision."""
    values = []
    strip = None
    while len(values) < depth and 1 << len(values) < length:
        b, strip = next_multiplier(values, strip, length)
        values.append(b)
    return values


def evaluate(rows, depth, length):
    """Evaluate rows at the ordinary place before changing variables to Delta."""
    images = [
        polynomial(word, min(word.bit_length(), length - mask))
        for mask, word in enumerate(rows[:length])
    ]
    b = multipliers(depth, length)
    for i in reversed(range(len(b))):
        step = 1 << i
        for j in range(min(step, len(images) - step)):
            images[j] += b[i].mul_low(images[j + step], length - j)
    return images[0]


def dimensions(n, width_bits):
    """Shortest cut with 4 * width * stride <= twice the number of rows."""
    cut = (n + width_bits + 2) // 2
    assert cut <= n
    stride_bits = n - cut
    length_bits = 2 + width_bits + stride_bits
    assert length_bits <= cut + 1 and length_bits + 1 > cut
    return cut, stride_bits, length_bits


def shorter(n, width):
    """Produce the paired seed directly, skipping the high levels of the table."""
    assert n >= 2 and 0 < width <= 1 << (n - 1)
    cut, stride_bits, length_bits = dimensions(n, (width - 1).bit_length())
    stride = 1 << stride_bits
    length = 4 * stride * width
    assert length <= 1 << length_bits
    rows = coefficients(cut, (cut + 1) // 2)
    low = evaluate(rows, cut, length)
    odd = nmod_poly([int(low[stride * i]) for i in range(1, 4 * width, 2)], 2)
    # The only delayed power with index an odd multiple of stride is t^stride.
    if n % 2 == 0:
        odd[0] += 1
    level = width.bit_length() - 1
    unit = multipliers(level + 1, 2 * width + (1 << level))[-1].right_shift(1 << level)
    product = odd.mul_low(unit, 2 * width)
    return nmod_poly([int(product[2 * i]) for i in range(width)], 2)


def decode(v, width):
    delta = series((i * i for i in range(1, isqrt(width - 1) + 1, 2)), width)
    return substitute(v, delta, width)


def top_pair(n, width):
    """Earlier highest-two-bit projection including construction of its full table."""
    rows = coefficients(n + 2, (n + 3) // 2)
    x = split(rows, 4 << n, 2 << n, width)[0]
    return (x + x.left_shift(1)).truncate(width)


def verify_full_precision():
    """Compare the whole valid prefix at small depths with the full group projection."""
    checks = marks = 0
    for n in range(2, 9):
        size = 1 << n
        width = size // 2
        rows = coefficients(n + 2, (n + 3) // 2)[3 * size :]
        assert any(rows[size // 2 :])  # The top field bit is essential.
        actual = evaluate(rows, n, size - 1)
        assert actual.truncate(width - 1).is_zero()
        compressed = shorter(n, width)
        assert compressed == actual.right_shift(width - 1) == primary(n + 3, width)
        decoded = decode(compressed, width)
        expected = direct_masks(4 * size * width)
        for i in range(width):
            mask = expected[size * (4 * i + 1)]
            if i:
                mask ^= expected[size * (4 * i - 1)]
            bit = mask.bit_count() % 2
            assert bit == int(decoded[i])
            checks += 1
            marks += bit
        for stop in (1, max(1, width - 1), width // 2 + 1):
            assert shorter(n, stop) == compressed.truncate(stop)
    print("Boundary pair labels and marks", checks, marks)


def benchmark(n, width):
    """Compare standalone seed and end-to-end calculations using identical labels."""
    times = []
    for _ in range(3):
        start = process_time()
        seed = shorter(n, width)
        built = process_time()
        decoded = decode(seed, width)
        end = process_time()
        original = top_pair(n, width)
        table = process_time()
        full = primary(n + 3, width)
        via_scalar = decode(full, width)
        scalar = process_time()
        primes, _ = ordinary(n + 1, 2 << n, 2 * width - 1)
        stop = process_time()
        assert seed == full and decoded == original == via_scalar
        times.append(
            (built - start, end - start, table - end, scalar - table, stop - scalar)
        )
    cut, _, precision = dimensions(n, (width - 1).bit_length())
    print(
        n,
        width,
        cut,
        1 << precision,
        sum(primes),
        *(round(1000 * median(t), 4) for t in zip(*times, strict=True)),
    )


def choose_witness(n, size):
    """A norm 17u² with an odd root in the third quarter at level n+2."""
    root = int(least_root(17, n + 5))
    period = 16 * size
    if n < 30:
        for u in range(1, 64, 2):
            if u % 17 == 0:
                continue
            b = min(u * root % period, -u * root % period) - 4 * size
            if 17 * u * u < min(8 * size * (2 * size - b), 20 * size * (b - size)):
                return u, b
        raise AssertionError("Missing small witness")

    for j in range(1, 65):
        step = 34 * j * root % period
        if step > period // 2:
            step = period - step
            root = period - root
        if 64 * step <= period:
            break
    assert 64 * step <= period and step**2 >= 32 * size
    target = (13 * period + 39) // 40
    steps = ((target - root) % period + step - 1) // step
    u = 1 + 34 * j * steps
    b = u * root % period - 4 * size
    assert u * u < 7000**2 * size and 6 * size <= 5 * b <= 8 * size
    return u, b


def check_ordered_slots():
    """Verify that each leading input survives the sections and final substitution."""
    n, width = 9, 8
    cut, stride_bits, precision = dimensions(n, 3)
    size, stride = 1 << cut, 1 << stride_bits
    unit = multipliers(4, 24)[-1].right_shift(8)
    values = multipliers(cut, 1 << precision)
    products = [nmod_poly([1], 2)]
    for value in values:
        products += [entry.mul_low(value, 1 << precision) for entry in products]
    inverse = {gray(i): i for i in range(size)}
    checked = 0
    for label in range(width):
        target = stride * (4 * label + 1)
        for d in range(target // 2 + 1):
            degree = target - d
            i = inverse[d]
            assert size * (2 * degree + d.bit_count()) > i * (size - 1 - i)
            row = products[d].left_shift(degree)
            odd = nmod_poly([int(row[stride * j]) for j in range(1, 4 * width, 2)], 2)
            image = odd.mul_low(unit, 2 * width)
            seed = nmod_poly([int(image[2 * j]) for j in range(width)], 2)
            decoded = decode(seed, width)
            assert decoded.truncate(label).is_zero() and decoded[label] == 1
            checked += 1
    print("Ordered monomial tests", checked)


def verify_witnesses():
    """Compare the four root orders at the chosen place with the other involution."""
    for n in (*range(5, 129), 255, 256, 511, 1024, 2048):
        size = 1 << n
        u, b = choose_witness(n, size)
        assert u % 2 and u % 17 and size < b < 2 * size
        mark = 17 * u * u
        assert ((4 * size + b) ** 2 - mark) % (32 * size) == 0
        k = (b - 1) // 2
        orders = []
        for place in (k, size - 1 - k):
            for j in (
                place,
                2 * size - 1 - place,
                2 * size + place,
                4 * size - 1 - place,
            ):
                low = min(j, 4 * size - 1 - j)
                shift = 5 * size // 2 - 1 - place - low
                orders.append(32 * size * shift - (2 * j + 1) ** 2)
        assert orders[2] + mark < min(orders[:2] + orders[3:])
        assert mark < 8 * size * size
    print("Distinct-place witnesses at levels 5 through 128 and five larger levels")


def prize():
    n = M - 3
    cut, stride, precision = dimensions(n, WIDTH.bit_length() - 1)
    assert (cut, stride, precision) == (166_096_417, 166_096_388, 166_096_417)
    print("Prize n, cut, log2 stride and log2 prefix", n, cut, stride, precision)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    verify_full_precision()
    check_ordered_slots()
    verify_witnesses()
    prize()
    print(
        "n width cut prefix primes, ms for seed / with decode / full table / scalar / sieve"
    )
    for n in (6, 8, 10, 11):
        benchmark(n, 16)
