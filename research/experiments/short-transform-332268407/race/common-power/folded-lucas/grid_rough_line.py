"""Pairwise independent progression addresses and a compressed exact strike reporter."""

from collections import Counter
from itertools import combinations, product
from math import comb, factorial, gcd, prod
from random import Random
from statistics import median
from time import process_time

from flint import arb, ctx

from grid_affine_depth import mertens
from grid_order_new_theta36_rowjump import small_values
from grid_strip_holdout import small_primes
from proth_diffusion_auxtrace import floor_sum


def locations(count, modulus, slope, start, width):
    """Recover indices from the short modular values, including repeated periods."""
    slope %= modulus
    start %= modulus
    g = gcd(slope, modulus)
    period = modulus // g
    inverse = pow(slope // g, -1, period)
    for z in small_values(min(count, period), modulus, slope, start, width):
        first = ((z - start) // g * inverse) % period
        yield from range(first, count, period)


def compress(count, mod, start, slope, scale):
    """Certify that rounding down preserves every wrap, reverting to exact integers."""
    true_sum = floor_sum(count, mod, slope, start)
    a = start * scale // mod
    b = slope * scale // mod
    if floor_sum(count, scale, b, a) == true_sum:
        return a, b, scale
    return start, slope, mod


def strikes(count, compact, p, mod, start, slope, target):
    """Return indices whose cyclic address equals target modulo a screen prime."""
    if not mod:
        yield from locations(count, p, slope, start - target, 1)
        return
    a, b, scale = compact
    inv = pow(mod, -1, p)
    c = (start - target) * inv % p
    d = slope * inv % p
    yield from locations(count, p * scale, b - d * scale, a - c * scale, scale)


def check_pairs():
    # Every padding value independently receives a fresh address in [0,8).
    size, mod, count = 8, 11, 7
    tables = [Counter() for _ in combinations(range(count), 2)]
    for start, slope in product(range(mod), repeat=2):
        row = [(start + i * slope) % mod for i in range(count)]
        for table, (left, right) in zip(tables, combinations(row, 2)):
            a = range(size) if left >= size else [left] * size
            b = range(size) if right >= size else [right] * size
            table.update(product(a, b))
    assert all(len(t) == size ** 2 and set(t.values()) == {mod ** 2} for t in tables)
    print("Exhaustive pair tables", len(tables))


def check_screen():
    # The original reduced grid with padding and a deterministic small compression.
    size, mod, count = 16_384, 16_411, 16_384
    first, step = 33_556_075, 1798
    rand = Random(20261221)
    starts = [(180, 0), (0, 1), (mod - 1, mod - 1)]
    starts += [(rand.randrange(mod), rand.randrange(mod)) for _ in range(8)]
    patched = fallbacks = hits = 0
    for start, slope in starts:
        raw = [(start + slope * i) % mod for i in range(count)]
        padding = set(locations(count, mod, slope, start - size, mod - size))
        assert padding == {i for i, k in enumerate(raw) if k >= size}
        patched += len(padding)
        final = [k if k < size else rand.randrange(size) for k in raw]
        for scale in [8, 2 ** 32]:
            compact = compress(count, mod, start, slope, scale)
            fallbacks += compact[2] == mod
            for p in [*small_primes(257), mod]:
                if step % p == 0:
                    continue
                target = -first * pow(step, -1, p) % p
                marked = set(strikes(count, compact, p, mod % p, start % p, slope % p, target))
                marked -= padding
                marked.update(i for i in padding if final[i] % p == target)
                direct = {i for i, k in enumerate(final) if (first + step * k) % p == 0}
                assert marked == direct
                hits += len(marked)
    print("Patched slots, exact fallbacks, matched hits across comparisons", patched, fallbacks, hits)


def benchmark():
    # Given small residues, compare marking all hits with a direct modular loop.
    rand = Random(20261221)
    count = 16_384
    size = 2 ** 32_768
    wheel = prod(small_primes(count))
    mod = 1 + wheel * ((size + wheel - 1) // wheel)
    start, slope = rand.randrange(mod), rand.randrange(mod)
    compact = compress(count, mod, start, slope, 2 ** 64)
    a, b, scale = compact
    assert scale == 2 ** 64
    screen = [p for p in small_primes(100_000) if p > 1000]
    records = [(p, mod % p, start % p, slope % p, rand.randrange(p))
               for p in rand.sample(screen, 256)]
    wraps = [(a + i * b) // scale for i in range(count)]
    measured = []
    for _ in range(3):
        t0 = process_time()
        fast = [sorted(strikes(count, compact, *record)) for record in records]
        t1 = process_time()
        slow = [[i for i, w in enumerate(wraps) if (z + v*i - w*u - target) % p == 0]
                for p, u, z, v, target in records]
        t2 = process_time()
        assert fast == slow
        measured.append((t1 - t0, t2 - t1))
    print("Benchmark hits, jump and direct CPU seconds", sum(map(len, fast)),
          *(median(times) for times in zip(*measured)))


def scale_check():
    n = 332_192_810
    groups, count = 8, 9_994_000
    two = arb(2)
    # The elementary primorial bound W <= 4^count suffices.
    assert 2 * count + 1 < 221_243_944 - 1000
    assert arb(count * (count + 1)) / (2 * two ** 64) + two ** -1000 < arb("0.00000271")
    low = 2 * (1 - two ** -80) / ((n + 1) * two.log())
    high = 2 * (1 + two ** -80) / (n * two.log())
    hit = count * low - comb(count, 2) * high ** 2
    total = 1 - (1 - hit) ** groups
    print("Raw count and prime probability lower before trimming", groups * count, total)
    assert mertens(50)[1].log() < 5
    assert arb(5) ** 257 / factorial(257) + two ** (50 * 256 + 1 - 221_243_944) < two ** -800
    for depth, cap in [(28, 4_630_000), (40, 3_240_000), (50, 2_592_000)]:
        mean = groups * count * (2 / mertens(depth)[0] + two ** -800)
        assert mean < cap
        success = total - mean / (4 * cap * (cap - mean)) - two ** -60
        print("Depth, cap, survivor mean upper, success lower", depth, cap, mean, success)
        assert success > arb("0.5")


if __name__ == "__main__":
    ctx.prec = 128
    check_pairs()
    check_screen()
    benchmark()
    scale_check()
