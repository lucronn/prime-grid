"""Check the grouped far-row recurrence and its even-section identity."""

from math import isqrt
from time import process_time

from flint import ctx, nmod_poly

from grid_parallel_pelldisk import SHIFT, H, M, build_z
from grid_parallel_pelldisklog import series
from grid_parallel_pelldisklowlog import ONE, next_multiplier
from grid_parallel_pelldisklowrank import gray
from grid_parallel_pelldiskmix import advance, coefficients
from grid_parallel_pelldiskodds import CLEAN


def permits(u, w):
    """Gray words must agree on the zero bits of the predecessor w."""
    return ((gray(u) ^ gray(w)) & ~w) == 0


def entry(table, base, v, u, total):
    """Read X_h(v,u,T) directly from a forward table."""
    mask = gray(base - (1 << v) + u)
    weight = base - base**2 // len(table) - (1 << v) - u + 2 * total
    degree, rem = divmod(weight - mask.bit_count(), 2)
    assert rem == 0
    if degree < 0:
        return 0
    return (table[mask] >> degree) & 1


def kernels(limit):
    """Construct H_w from the multiplier products and check the half-power identity."""
    width = 2 * limit + 1
    multipliers = []
    strip = None
    for _ in range(limit.bit_length()):
        value, strip = next_multiplier(multipliers, strip, width)
        multipliers.append(value)
    products = []
    for w in range(limit):
        mask = gray(w)
        product = ONE
        for i, value in enumerate(multipliers):
            if (mask >> i) & 1:
                product = product.mul_low(value, width)
        shift = (w + mask.bit_count()) // 2
        assert product.truncate(shift).is_zero()
        products.append(product.right_shift(shift).truncate(limit + 1))
        test = nmod_poly([], 2)
        for u in range(w + 1):
            if permits(u, w):
                test += products[u].pow_trunc(2, limit + 1).left_shift(u)
        assert test.truncate(limit + 1) == products[w]
    return products


def check_groups(parent, target, base, s):
    """Compare individual bits and their XORs with the reverse recurrence."""
    checked = hits = groups = nonzero = 0
    for total in range(1, min(16, 1 << (s - 2)) + 1):
        for u in range(total):
            child_total = 2 * total - u
            first = (child_total - 1).bit_length() + 1
            if first >= s:
                continue
            children = [w for w in range(u, child_total) if permits(u, w)]
            group = 0
            for v in range(first, s):
                bit = entry(target, base, v, u, total)
                reduced = 0
                for w in children:
                    reduced ^= entry(parent, base, v, w, child_total)
                assert bit == reduced
                checked += 1
                hits += bit
                group ^= bit
            groups += 1
            nonzero += group
    return checked, hits, groups, nonzero


def contribution(table, base, block, products, bound):
    """Sum each XOR group against its common kernel through degree bound."""
    value = nmod_poly([], 2)
    for total in range(1, bound + 1):
        for u in range(total):
            bit = 0
            for v in block:
                bit ^= entry(table, base, v, u, total)
            if bit:
                value += products[u].left_shift(total)
    return value.truncate(bound + 1)


def reduced():
    products = kernels(32)
    delta = series((i * i for i in range(1, isqrt(32) + 1, 2)), 33)
    checks = hits = groups = nonzero = 0
    prefixes = entries = ones = 0
    for h in range(8, 14):
        parent = coefficients(h - 1, h // 2)
        target = advance(parent)
        half = 1 << (h - 1)
        for s in range((h + 2) // 2, h - 1):
            for base in range(1 << s, half, 2 << s):
                assert base**2 % (2 << h) == 0
                count, set_bits, blocks, active = check_groups(parent, target, base, s)
                checks += count
                hits += set_bits
                groups += blocks
                nonzero += active
                for first in range(2, s):
                    block = range(first, s)
                    n = min(16, 1 << (first - 2))
                    high = contribution(target, base, block, products, n)
                    low = contribution(parent, base, block, products, 2 * n)
                    assert nmod_poly(low.coeffs()[::2], 2) == high
                    high_z = high.compose_mod(delta, ONE.left_shift(n + 1))
                    low_z = low.compose_mod(delta, ONE.left_shift(2 * n + 1))
                    assert nmod_poly(low_z.coeffs()[::2], 2) == high_z
                    prefixes += 1
                    entries += n
                    ones += sum(int(x) for x in high_z.coeffs())
    assert (checks, hits, groups, nonzero) == (19_710, 1_613, 8_808, 1_211)
    assert (prefixes, entries, ones) == (405, 2_706, 260)
    print(
        "Coefficient readings, hits, groups, nonzero groups",
        checks,
        hits,
        groups,
        nonzero,
    )
    print("Even-section prefixes, positive indices, set bits", prefixes, entries, ones)


def prize_bounds():
    """Conservative address counts from the first CLEAN labels in numerical order."""
    z = build_z()
    last = M - 3 - (SHIFT - 2) - z.bit_length()
    first = H.bit_length()
    assert last == 617_734 and first == 31
    assert z % 4 == 1 and last + 32 < SHIFT - 2
    divisors = (13, 19, 120_907, 11)
    for j, divisor in enumerate(divisors):
        value = 1 + int(z % divisor) * pow(2, SHIFT, divisor)
        assert (value + (1 + 15 * j) * pow(2, M, divisor)) % divisor == 0
    d = 125
    windows = 1 << (d + 5)
    smallest = (1 + 15 * len(divisors)) << d
    assert d + first <= last and smallest - 3 * windows // 2 >= 1 << d
    print("Reverse steps and minimum packed windows per nonempty XOR", d + 32, windows)
    index_sum = CLEAN * (CLEAN - 1) // 2
    label_sum = CLEAN + 15 * index_sum
    odd_labels = (CLEAN + 1) // 2
    start = (label_sum + odd_labels) // 2
    assert start == 260_483_750_152_963
    print(
        "At d=0, disjoint groups and individual inputs",
        start,
        start * (last - first + 1),
    )
    for d in (20, last - first):
        bound = (15 * index_sum) << (d - 1)
        assert d + first <= last
        if d == 20:
            assert bound == 273_137_002_245_948_702_720
            print("At d=20, disjoint groups", bound)
        else:
            print("At d, lower bound in bits", d, bound.bit_length())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start_time = process_time()
    reduced()
    prize_bounds()
    print("CPU seconds", process_time() - start_time)
