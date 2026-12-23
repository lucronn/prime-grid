"""Combine all low disk scales via binary sections in a squarefree basis."""

from functools import cache
from math import isqrt
from statistics import median
from time import process_time

from flint import ctx, fmpz

from grid_parallel_pelldisk import RADIUS_BITS, SHIFT, M, T
from grid_parallel_pelldiskendpoint import polynomial, substitute
from grid_parallel_pelldiskfold import direct_count
from grid_parallel_pelldisklog import series
from grid_parallel_pelldisklowlog import next_multiplier
from grid_parallel_pelldiskprune import CUTOFF, direct_marks, sieve


def intervals(mask):
    """Return the freely chosen bits and the required ones in a column."""
    free = 0
    suffix = mask
    while suffix:
        free ^= suffix
        suffix >>= 1
    return free, mask & ~free


def mix(rows):
    """Each consecutive pair of blocks needs one direction of XOR."""
    step = 1
    while step < len(rows):
        for start in range(0, len(rows), 2 * step):
            if start.bit_count() % 2:
                target, source = start + step, start
            else:
                target, source = start, start + step
            for i in range(step):
                rows[target + i] ^= rows[source + i]
        step *= 2


@cache
def masks(size):
    """Alternate runs of one and zero bits, starting with ones at the low end."""
    return [((1 << size) - 1) // ((1 << (1 << i)) + 1) for i in range(size.bit_length() - 1)]


def halve(word, stages):
    """Pack the even coefficients at half their indices."""
    word &= stages[0]
    shift = 1
    for mask in stages[1:]:
        word = (word | word >> shift) & mask
        shift <<= 1
    return word


def advance(coefficients):
    rows = []
    for mask, polynomial_bits in enumerate(coefficients):
        _, required = intervals(mask)
        offset = mask - 2 * required + required.bit_count()
        rows.append(polynomial_bits << offset)
    mix(rows)
    size = 1 << max(1, (max(rows).bit_length() - 1).bit_length())
    stages = masks(size)
    low = []
    high = []
    for mask, word in enumerate(rows):
        shift = mask.bit_count()
        assert not word & ((1 << shift) - 1)
        word >>= shift
        low.append(halve(word, stages))
        high.append(halve(word >> 1, stages))
    return low + high


def expand(coefficients):
    """Literal interval expansion for timing and comparison with the butterfly."""
    size = len(coefficients)
    output = [0] * (2 * size)
    stages = masks(1 << max(1, (max(coefficients).bit_length() + size).bit_length()))
    for mask, word in enumerate(coefficients):
        free, required = intervals(mask)
        subset = free
        while True:
            shifted = word << (mask - 2 * required - subset.bit_count())
            row = required | subset
            output[row] ^= halve(shifted, stages)
            output[row + size] ^= halve(shifted >> 1, stages)
            if not subset:
                break
            subset = (subset - 1) & free
    return output


def coefficients(depth, cutoff, transition=advance):
    """Delay the first nonconstant basis term of scale j until level 2j."""
    rows = [0]
    for level in range(depth):
        if level % 2 == 0 and level // 2 < cutoff:
            rows[0] ^= 2
        rows = transition(rows)
    return rows


def rank(rows):
    pivots = {}
    for word in rows:
        while word:
            k = word.bit_length()
            if k not in pivots:
                pivots[k] = word
                break
            word ^= pivots[k]
    return len(pivots)


def evaluate(rows, depth, cutoff, length):
    """Substitute each B_i, then the odd-square series Δ and the output unit P_h."""
    values = [
        polynomial(bits, min(bits.bit_length(), length - mask))
        for mask, bits in enumerate(rows[:length])
    ]
    multipliers = []
    strip = None
    for level in range(depth):
        if 1 << level >= length:
            break
        b, strip = next_multiplier(multipliers, strip, length)
        multipliers.append(b)
    for level in reversed(range(len(multipliers))):
        stride = 1 << level
        for i in range(min(stride, length - stride)):
            values[i] += multipliers[level].mul_low(values[i + stride], length - i)
    value = values[0]
    for j in range((depth + 1) // 2, cutoff):
        degree = 1 << (2 * j - depth)
        if degree >= length:
            break
        value[degree] += 1
    delta = series((a * a for a in range(1, isqrt(length - 1) + 1, 2)), length)
    result = substitute(value, delta, length)
    indices = [0]
    a = 1
    while (2 << depth) * a * a - a < length:
        for index in ((2 << depth) * a * a - a, (2 << depth) * a * a + a):
            if index < length:
                indices.append(index)
        a += 1
    return result.mul_low(series(indices, length), length)


def read_grid(step, shift, count, depth):
    stride = 8 << depth
    assert (shift - 1) % stride == step % stride == 0
    low = (shift - 1 + step) // stride
    hop = 15 * step // stride
    length = low + (count - 1) * hop + 1
    cutoff = isqrt((length - 1) << depth).bit_length()
    rows = coefficients(depth, cutoff)
    output = evaluate(rows, depth, cutoff, length)
    return [int(output[low + i * hop]) for i in range(count)]


def check_powers():
    """Verify the binary mixing matrix and its order after removing the shifts."""
    for h in range(1, 10):
        size = 1 << h
        rows = [1 << i for i in range(size)]
        mix(rows)
        entries = 0
        for i in range(size):
            free, required = intervals(i)
            assert i - 2 * required == (free + 1) // 2
            for j in range(size):
                valid = (j & ~free) == required
                assert ((rows[j] >> i) & 1) == valid
                entries += valid
        assert entries == 3**h
        differences = [row ^ (1 << i) for i, row in enumerate(rows)]
        assert rank(differences) == size - 1
        test = list(range(size))
        initial = test.copy()
        for _ in range(size // 2):
            mix(test)
        assert test != initial
        for _ in range(size // 2):
            mix(test)
        assert test == initial
    print("Checked matrices and orders through", size)


def benchmark(function, *args):
    times = []
    for _ in range(3):
        start = process_time()
        result = function(*args)
        times.append((process_time() - start) * 1000)
    return result, round(median(times), 4)


def check_grid(step, shift, count, depth):
    args = step, shift, count
    result, ms = benchmark(read_grid, *args, depth)
    direct, direct_ms = benchmark(direct_marks, *args)
    (primes, squarefree), sieve_ms = benchmark(sieve, *args)
    assert result == direct
    for i, bit in enumerate(result):
        n = shift + step * (1 + 15 * i)
        assert bit == direct_count(n) % 2
        assert bit * squarefree[i] == primes[i] == int(fmpz(n).is_prime())
    print(
        "Grid, depth, marks, primes, CPU ms for basis/direct/sieve",
        args,
        depth,
        sum(result),
        sum(primes),
        ms,
        direct_ms,
        sieve_ms,
    )


def compare():
    for depth in (5, 8, 10, 12, 13):
        cutoff = (depth + 1) // 2
        fast, ms = benchmark(coefficients, depth, cutoff)
        if depth <= 10:
            literal, literal_ms = benchmark(coefficients, depth, cutoff, expand)
            assert literal == fast
        else:
            literal_ms = None
        print(
            "Depth, nonzero terms, occupied rows, max length, rank, CPU ms for fast/literal",
            depth,
            sum(v.bit_count() for v in fast),
            sum(bool(v) for v in fast),
            max(fast).bit_length(),
            rank(fast),
            ms,
            literal_ms,
        )


def check_sizes():
    h = RADIUS_BITS - 2
    assert h == 166_096_417 and h < SHIFT - 3 and 2 * CUTOFF < h
    assert M - 3 - h == 166_096_388 and 1 + 15 * (T - 1) < 2**30
    assert h - 4 == 166_096_413
    print("Prize cutoff, basis log2, index bit bound", CUTOFF, h, h + 1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for this replay")
    ctx.threads = 1
    check_sizes()
    check_powers()
    compare()
    for grid in ((256, 1, 64, 5), (4096, 1, 64, 9), (65536, 61441, 16, 9)):
        check_grid(*grid)
