"""Check output pruning and exact row reuse for the screened ordinary cyclic square."""

from contextlib import redirect_stdout
from io import StringIO
from math import gcd

from flint import ctx, fmpz, fmpz_poly

from grid_parallel_pellnormread import WIDTH, M, lift, positions
from grid_parallel_pellpositivesquare import STEP, code, cyclic_product, row, threshold
from grid_parallel_pellsquareband import END, REMAINING, remaining_mask
from grid_strip_holdout import small_primes

PRIME = 65537


def occupancy(mask, bits):
    """Count distinct occupied residues after retaining 0 through bits low bits."""
    assert 0 < mask and mask.bit_length() <= 1 << bits
    counts = [0] * (bits + 1)
    for b in range(bits, 0, -1):
        counts[b] = mask.bit_count()
        half = 1 << (b - 1)
        mask = (mask | (mask >> half)) & ((1 << half) - 1)
    counts[0] = mask.bit_count()
    return counts


def butterfly_excess(counts):
    """Return the exact number of inverse butterflies above the transform length."""
    bits = len(counts) - 1
    assert counts[0] == 1
    return sum(counts[bits - 1 - level] << level for level in range(bits)) - (1 << bits)


def transform(values, root, wanted, stats):
    """Evaluate only requested DFT outputs and count the nodes actually visited."""
    if len(values) == 1:
        stats["leaves"] += 1
        return {0: values[0]}
    half = len(values) // 2
    shared = {j % half for j in wanted}
    stats["butterflies"] += len(shared)
    smaller_root = root * root % PRIME
    even = transform(values[::2], smaller_root, shared, stats)
    odd = transform(values[1::2], smaller_root, shared, stats)
    result = {}
    for j in shared:
        value = pow(root, j, PRIME) * odd[j]
        if j in wanted:
            result[j] = (even[j] + value) % PRIME
        if j + half in wanted:
            result[j + half] = (even[j] - value) % PRIME
    return result


def check_transform(values, width, selected, reference):
    """Check pruning and frequency grouping separately in a small exact field."""
    size = len(values)
    assert (PRIME - 1) % size == 0
    root = pow(3, (PRIME - 1) // size, PRIME)
    assert pow(root, size // 2, PRIME) == PRIME - 1
    forward = transform(
        [v % PRIME for v in values], root, range(size), {"leaves": 0, "butterflies": 0}
    )
    squared = [forward[j] ** 2 % PRIME for j in range(size)]
    d = size // width
    inverse = pow(root, -1, PRIME)
    stats = {"leaves": 0, "butterflies": 0}
    full = transform(squared, inverse, {d * j for j in selected}, stats)
    counts = occupancy(sum(1 << j for j in selected), width.bit_length() - 1)
    assert stats == {"leaves": size, "butterflies": size + butterfly_excess(counts)}
    grouped = [sum(squared[h::width]) % PRIME for h in range(width)]
    short = transform(grouped, pow(inverse, d, PRIME), selected, {"leaves": 0, "butterflies": 0})
    for j in selected:
        assert short[j] == full[d * j] == int(reference[d * j] * size % PRIME)
    return stats["butterflies"]


def projected_square(values, d):
    """Compute the coefficients at multiples of d over the integers."""
    width = len(values) // d
    rows = [fmpz_poly(values[j::d]) for j in range(d)]
    cross = rows[d // 2] ** 2
    for j in range(1, d // 2):
        cross += 2 * rows[j] * rows[d - j]
    product = rows[0] ** 2 + cross.left_shift(1)
    return product.truncate(width) + product.right_shift(width)


def check_spectrum(values):
    """Inspect primitive Fourier samples by exact reduction modulo each cyclotomic."""
    largest = max(values)
    assert values.count(largest) % 2 and sum(v for v in values if v < largest) < largest
    full_orbits = 0
    while len(values) > 1:
        half = len(values) // 2
        pairs = list(zip(values[:half], values[half:], strict=True))
        reduced = [x - y for x, y in pairs]
        assert any(reduced)
        if half >= 4:
            opposite = [-v for v in reduced]
            for unit in (-1, 1 + half, half - 1):
                twisted = [0] * half
                for j, value in enumerate(reduced):
                    turn, i = divmod(j * unit, half)
                    twisted[i] = -value if turn % 2 else value
                if twisted == reduced or twisted == opposite:
                    break
            else:
                full_orbits += half
        values = [x + y for x, y in pairs]
    assert values[0] > 0
    return full_orbits


def controls():
    labels = hits = coefficients = butterflies = 0
    frequencies = full_orbits = 0
    for m, b in ((5, 4), (7, 4), (7, 6), (9, 6), (9, 8), (11, 6)):
        width = 1 << b
        d = 1 << (m - 2)
        bits = m + b
        lower = 1 << (b // 2)
        values, _, index = row(bits, bits, lower)
        frequencies += len(values)
        full_orbits += check_spectrum(values)
        poly = fmpz_poly(values)
        full = cyclic_product(poly, poly, len(values))
        projected = projected_square(values, d)
        assert all(projected[j] == full[d * j] for j in range(width))
        coefficients += width
        selected = set()
        shift = lift(m, width)
        trial = list(small_primes(lower))
        for r in positions(width):
            target = abs(1 + (r << m))
            if any(target % p == 0 for p in trial):
                continue
            j = shift * r % width
            assert d * j == index[min(target, (1 << bits) - target)]
            selected.add(j)
            prime = bool(fmpz(target).is_prime())
            cut = bits * (4 * bits - threshold(target, bits))
            assert prime == (projected[j].bit_length() <= cut)
            labels += 1
            hits += prime
        butterflies += check_transform(values, width, selected, full)
    assert (coefficients, labels, hits, butterflies) == (480, 223, 105, 77_509)
    assert (frequencies, full_orbits) == (76_416, 76_392)
    print("Nonzero samples and samples in full squared orbits", frequencies, full_orbits)
    print(
        "Exact projected coefficients, screened labels, primes, inverse butterflies",
        coefficients,
        labels,
        hits,
        butterflies,
    )


def wraparound_bound(m, b, lower):
    """Return log2 of a lower bound on distinct occupied opposite row pairs per output."""
    u, rem = divmod(m - 11, 3)
    assert not rem and 4 * u >= m + b and u > lower.bit_length()
    assert lower < (1 << (b + 7)) and m % 2 == 1
    v_bits = m // 2 - 5 - u
    exponent = v_bits - (b + 11 + 2)
    assert exponent > 0
    return exponent


def check_wraparounds():
    m, b = 335, 8
    lower = 1 << (b + 6)
    exponent = wraparound_bound(m, b, lower)
    u = (m - 11) // 3
    limit = 1 << (m // 2 - 5 - u)
    modulus = 1 << (b + 11)
    cube_inverse = pow(3, -1, modulus // 2)
    step = 3 * modulus
    big = 1 << (m + b)
    seen = set()
    for r in range(1 << b):
        v = pow((r << 11) - 3, cube_inverse, modulus)
        v += (-v * pow(modulus, -1, 3) % 3) * modulus
        count = len(range(v, limit, step))
        assert 0 < v < step and count >= (1 << exponent)
        for w in (v, v + step * (count - 1)):
            a = w << u
            x = 1 + a
            y = 1 - a + a * a + (3 << (3 * u))
            assert gcd(x * y, 6) == 1 and lower < x < y < 1 << (m - 9)
            assert 4 * x * x < 3 * big and 4 * lower * y < 3 * big
            assert x * y > big and x * y % big == 1 + (r << m)
            assert x not in seen
            seen.add(x)
    print("Explicit wraparound pairs checked", len(seen))


def leading_bucket():
    """Verify the counts and representative inequalities for the screened input."""
    high = 3 << 33
    assert code(END + 1) == code(high - 1) == 68 and code(high) == 69
    assert 4 * END * high < 3 * WIDTH * (1 << 64) and M > 64
    assert STEP > 71

    def count(limit):
        return (limit + 5) // 6 + (limit + 1) // 6

    leading = count(high - 1) - count(END)
    assert leading == 2_582_651_679 and leading % 2
    odd, even = END + 4, END + 6
    assert odd % 8 == 5 and even % 8 == 7 and gcd(odd * even, 6) == 1
    assert END < odd < even < high < 1 << 35
    inverse = pow(odd, -1, 1 << 36)
    closest = min(inverse, (1 << 36) - inverse)
    assert closest == 32_615_538_387 and closest > high
    print(
        "Leading weights, odd index, even index, inverse representative",
        leading,
        odd,
        even,
        closest,
    )


def full_mask():
    with redirect_stdout(StringIO()):
        packed = remaining_mask()
    b = WIDTH.bit_length() - 1
    # t -> s(2 + 3t) preserves all low-bit occupancy counts because 3s is odd.
    assert b == 28 and lift(M, WIDTH) % 2 and len(packed) * 8 == WIDTH // 4
    counts = occupancy(int.from_bytes(packed, "little"), b)
    assert counts[b] == REMAINING == 4_788_331
    assert counts[18] == 1 << 18 and counts[19] == (1 << 19) - 18
    extra = butterfly_excess(counts)
    assert extra == 2_895_538_977
    bound = wraparound_bound(M, b, END)
    assert bound == 55_365_425
    print("Mask occupancy at 18 through 28 bits", counts[18:])
    print(
        "log2(length), butterflies above length, log2(wraparound lower bound)",
        M + b - 2,
        extra,
        bound,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    controls()
    check_wraparounds()
    leading_bucket()
    full_mask()
