"""Jump directly to a common dyadic section and combine repeated row windows."""

from collections import defaultdict
from functools import cache
from math import isqrt
from statistics import median
from time import process_time

from flint import ctx, fmpz, nmod_poly

from grid_parallel_pelldisk import SHIFT, H, M, build_z
from grid_parallel_pelldiskendpoint import polynomial, substitute
from grid_parallel_pelldiskfold import direct_count
from grid_parallel_pelldisklog import series, triangular_series
from grid_parallel_pelldisklowlog import ONE, next_multiplier
from grid_parallel_pelldisklowrank import gray
from grid_parallel_pelldiskmix import coefficients
from grid_parallel_pelldiskprune import scale_bits
from grid_parallel_pelldiskreversebound import reverse_step
from grid_strip_holdout import small_primes


def pieces(size, a, width):
    """List relevant rows of the low table, with their first permitted power and kernel."""
    assert 0 < a < size and width > 1 and width.bit_count() == 1
    c = (a - gray(a).bit_count() - a * a // size) // 2
    last = a + 2 * size * (width - 1)
    bit = a & -a
    assert a * a % (2 * size) == 0 and (4 * (a - a * a // size)) % width == 0
    assert a // bit % 4 == 1 and bit > 2 * width and size - a > width
    for sign, limit in ((1, last // (size - a)), (-1, last // (a + 1))):
        assert limit < bit // 2
        for r in range(limit + 1):
            i = a + r if sign == 1 else a - 1 - r
            mask = gray(r)
            start = c - mask
            # Use the order numerator at w = 0 to give the first possible w.
            b0 = size * (2 * start + gray(i).bit_count()) - i * (size - 1 - i)
            low = 1 + (-b0) // (2 * size)
            assert low >= 0
            if low >= width:
                continue
            if sign == 1:
                family = 0
            elif (1 << r.bit_length()) < width:
                family = 1
            else:
                family = 2
                mask ^= 1 << (r.bit_length() - 1)
            yield i, start, low, family, mask


def gather(rows, size, a, width):
    """XOR aligned coefficient windows before any substitution of series."""
    groups = defaultdict(int)
    window = (1 << width) - 1
    for i, start, low, family, mask in pieces(size, a, width):
        bits = rows[gray(i)]
        data = (bits >> start if start >= 0 else bits << (-start)) & window
        assert not data & ((1 << low) - 1)
        groups[family, mask] ^= data
    return groups


def evaluate(groups, width):
    """Evaluate the three families of series after grouping windows by mask."""
    # U_j = B_j / t^(2^j) for individual bits.
    maximum = max(mask for family, mask in groups)
    length = width + (1 << maximum.bit_length())
    b = []
    strip = None
    units = [ONE]
    for bit in range(maximum.bit_length()):
        value, strip = next_multiplier(b, strip, length)
        b.append(value)
        unit = value.right_shift(1 << bit).truncate(width)
        units += [x.mul_low(unit, width) for x in units]
    values = [nmod_poly([], 2) for _ in range(3)]
    for (family, mask), bits in groups.items():
        if bits:
            values[family] += polynomial(bits, width).mul_low(units[mask], width)
    delta = series((x * x for x in range(1, isqrt(width - 1) + 1, 2)), width)
    plus, minus, far = (substitute(poly, delta, width) for poly in values)
    fourth = triangular_series(width).pow_trunc(4, width)
    minus = minus.mul_low(fourth.inverse_series_trunc(width), width)
    return far + (plus + minus).mul_low(nmod_poly([1] * width, 2), width)


def direct(height, a, width):
    """Direct product of triangular-number and square series on each scale."""
    size = 1 << height
    step = 8 * size
    first = 4 * a + 1
    value = 0
    for bits in scale_bits(step, first, range(width)):
        value ^= bits
    return value


def ordinary(height, a, width):
    """Divisibility sieve for this full progression, including square flags."""
    step = 8 << height
    low = 4 * a + 1
    prime = bytearray([1]) * width
    squarefree = prime.copy()
    for p in small_primes(isqrt(low + step * (width - 1))):
        if p == 2:
            continue
        square = p * p
        root = -low * pow(step, -1, square) % square
        index = root % p
        if low + index * step == p:
            index += p
        prime[index::p] = bytes(len(prime[index::p]))
        squarefree[root::square] = bytes(len(squarefree[root::square]))
    return prime, squarefree


def verify(height, a, width):
    """Include all table construction costs, then compare independent entry points."""
    size = 1 << height
    times = []
    for _ in range(3):
        start = process_time()
        table = coefficients(height, (height + 1) // 2)
        built = process_time()
        groups = gather(table, size, a, width)
        val = evaluate(groups, width)
        mid = process_time()
        expected = direct(height, a, width)
        direct_done = process_time()
        primes, squarefree = ordinary(height, a, width)
        stop = process_time()
        times.append(
            (
                built - start,
                mid - built,
                mid - start,
                direct_done - mid,
                stop - direct_done,
            )
        )
    actual = sum(int(x) << i for i, x in enumerate(val.coeffs()))
    assert actual == expected
    near_only = evaluate(
        {key: bits for key, bits in groups.items() if key[0] != 2}, width
    )
    hits = checked = changed = missed = 0
    for label in range(width):
        n = 4 * a + 1 + 8 * size * label
        flag = (actual >> label) & 1
        assert primes[label] == int(fmpz(n).is_prime()) == flag * squarefree[label]
        if int(near_only[label]) != flag:
            changed += 1
            missed += primes[label]
        if not fmpz(n).is_square():
            assert direct_count(n) % 2 == flag
            checked += 1
        hits += flag
    times_ms = [round(median(part) * 1000, 4) for part in zip(*times, strict=True)]
    print(height, a, width, len(groups), hits, sum(primes), *times_ms)
    return width, hits, sum(primes), checked, changed, missed


def verify_reverse(height):
    """Check every net monomial, including internal cancellation in the windows."""
    size = 1 << height
    a = size // 4
    width = size // 128
    top = 4 * size * width
    assert a * a % (2 * top) == 0
    states = []
    for label in range(width):
        k = a + 2 * size * label
        terms = {(k, k)}
        level = top
        while level > size:
            terms = reverse_step(level, terms)
            level //= 2
        states.append(terms)

    # Each coefficient at w appears at that output, and may affect later ones.
    count = 0
    columns = {}
    for i, start, low, family, mask in pieces(size, a, width):
        for w in range(low, width):
            key = (family, mask, w)
            if key not in columns:
                columns[key] = evaluate({(family, mask): 1 << w}, width)
            response = columns[key]
            assert response[w] == 1
            b = size * (2 * (start + w) + gray(i).bit_count()) - i * (size - 1 - i)
            assert b > 0
            for label in range(w, width):
                if response[label]:
                    states[label].remove((i, b))
                    count += 1
    assert not any(states)
    return count


@cache
def volume(bits, stop):
    """Count u below 2^bits with cost P(u) < stop, and sum (stop - P(u))_+."""
    if stop <= 0:
        return 0, 0
    if bits == 0:
        return 1, stop
    if bits == 1:
        return 1 + int(stop > 1), 2 * stop - 1
    size = 1 << bits
    if stop >= 2 * size:
        total = (size // 4) * (3 * size - bits - 3)
        return size, size * stop - total
    half = 1 << (bits - 1)
    a = volume(bits - 1, stop)
    b = volume(bits - 2, stop - 2 * half + 1)
    c = volume(bits - 1, stop - half)
    d = volume(bits - 2, stop - half)
    return a[0] + b[0] + c[0] - d[0], a[1] + b[1] + c[1] - d[1]


def census(stop, z):
    """Count full-size windows and their widths without enumerating individual rows."""
    gap = M - SHIFT
    start = gap - z.bit_length()
    max_width = (stop - 1).bit_length()
    assert 1 < max_width <= 30
    plus = volume(max_width, stop)
    near = list(volume(0, stop - 1))
    for v in range(1, max_width):
        rows, bits = volume(v - 1, stop - 1)
        near[0] += rows
        near[1] += bits
    # The first distant band already covers every possible u in later bands.
    packed = volume(max_width - 1, stop - 1)
    assert packed == volume(max_width, stop - 1)
    same = start - max_width
    full = [r * same for r in packed]
    for v in range(start, start + 32):
        value = int(z >> (gap - 1 - v - 64))
        bias, tail = divmod(value, 1 << 64)
        assert tail > 0
        if bias >= stop:
            break
        rows, bits = volume(max_width, stop - bias - 1)
        full[0] += rows
        full[1] += bits
    else:
        raise AssertionError("The last distant band was not reached")

    raw = tuple(sum(r) for r in zip(plus, near, full, strict=True))
    grouped = tuple(sum(r) for r in zip(plus, near, packed, strict=True))
    print(
        "Prefix length, rows and bits before and after grouping", stop, *raw, *grouped
    )
    return raw, grouped


def validate_volume():
    for bits in range(10):
        size = 1 << bits
        costs = [gray(i) + (i - gray(i).bit_count()) // 2 for i in range(size)]
        assert min(costs) == 0 and max(costs) < 2 * size
        if bits:
            assert min(costs[size // 2 :]) == size - 1
        for stop in range(2 * size + 2):
            positive = [stop - j for j in costs if j < stop]
            assert volume(bits, stop) == (len(positive), sum(positive))


def prize():
    z = build_z()
    assert z % 4 == 1 and M - SHIFT - z.bit_length() == 617735
    assert H == 1 << 30
    # The last labels and survivors are from the independently checked trial screen.
    for stop in (62, 2 + 15 * 71_582_780, H):
        raw, grouped = census(stop, z)
        assert grouped[1] < raw[1]
    assert raw == (331_644_489_695_262, 222_562_512_970_541_908_885_534)
    assert grouped == (1_610_612_766, 1_224_979_110_187_499_550)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    validate_volume()
    prize()
    literal = sum(verify_reverse(h) for h in range(10, 14))
    print("Net reverse terms compared", literal)
    trials = []
    print(
        "h, J, length, groups, marks, primes, ms for table / jump / combined / direct / sieve"
    )
    for h in range(10, 15):
        for j in (1 << (h - 2), 5 << (h - 3), 9 << (h - 4)):
            width = 1 << (h - 7)
            if j == 9 << (h - 4):
                width //= 2
            trials.append(verify(h, j, width))
    print(
        "Labels, marks, primes, circle checks, changes and missed primes without distant rows",
        *(sum(t) for t in zip(*trials, strict=True)),
    )
