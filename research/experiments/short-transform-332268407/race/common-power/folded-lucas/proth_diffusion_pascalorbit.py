"""One leading term across 112 fixed-stride prime rows in a common residue."""

from collections import defaultdict
from math import isqrt
from random import Random
from time import process_time

from flint import arb, ctx, fmpz
from gmpy2 import mpz

from proth_diffusion_pascalrow import LEVELS, SIEVE_BITS, S
from proth_diffusion_pascalwheel import certificate
from proth_diffusion_slope import direct
from proth_eta import EXPONENT

DEPTH = 55_365_000
LINES = 7
WIDTH = 16
COUNT = 1 << 20


def bound():
    m = EXPONENT + 2
    address_bits = m - S - DEPTH
    assert address_bits == 166_096_862
    assert address_bits - (m + 30) // 2 == 443
    assert S + DEPTH + 3 + 2 < (m + 30) // 2
    assert address_bits - 3 - (m + 30) // 2 - 30 >= 410
    assert 2 * (S - 2) >= m - S
    assert m - 2 * (S + DEPTH) + 1 == 916
    log2 = arb(2).log()
    slack = arb(2) ** -80
    n = COUNT - 1
    low = n * 3 / ((m + 29) * log2) - slack
    high = n * 3 / ((m + 1) * log2) + slack
    same = n * (n - 1) * arb("1.112") * 9 / ((m + 1) * SIEVE_BITS * log2**2) + slack
    pairs = WIDTH * same + WIDTH * (WIDTH - 1) * high**2 + slack
    line = WIDTH * low - pairs / 2
    cap = WIDTH * high
    assert 0 < line < cap < 1
    any_prime = (1 - (1 - cap) ** LINES) * line / cap
    rate = 3 / ((m - 200) * log2)
    false = COUNT * (rate * (arb.pi() ** 2 / 9 - 1) + arb(2) ** -50) + slack
    collisions = 8 * (LINES * WIDTH) ** 2 * arb(2) ** (-address_bits)
    assert collisions < slack
    print(
        "Line ceiling, pair charge, one line, seven lines",
        cap,
        pairs / 2,
        line,
        any_prime,
    )
    for height in (32, 33, LEVELS):
        tail = arb.pi() * COUNT / (3 * (1 << height)) + slack
        loss = LINES * WIDTH * (tail + false + rate + slack) + collisions
        result = any_prime - loss
        print(
            "Levels, false / early / omitted / duplicate loss, first-hit floor",
            height,
            loss,
            result,
        )
        if height >= 33:
            assert result > arb(".50")
        if height == LEVELS:
            assert result > arb(".513292")


def address(a, z, s, m, d):
    """Use only the low m-2(s+d)+1 bits for the quadratic correction."""
    bits = m - s - d
    correction = m - 2 * (s + d) + 1
    assert 0 <= z and z.bit_length() <= bits
    if correction > 0:
        low = z % (1 << correction)
        term = 3 * low**2 % (1 << correction)
        z = z + (term << (s + d - 1))
        if z.bit_length() > bits:
            z -= type(z)(1) << bits
    return a + (z << d)


def operator_support(starts, step, period):
    """Apply four factors 1+shift^(2^j) by symmetric differences."""
    support = set()
    for start in starts:
        support.symmetric_difference_update([start])
    for i in range(4):
        moved = {(index + (step << i)) % period for index in support}
        support ^= moved
    return support


def origin_and_step(a, s, m, d):
    """A normalized affine parameter for the cyclic group exponents."""
    length = 1 << (m - s)
    c = 1 << (s - 2)
    w = 2 + 3 * a
    origin = w - c * w * (2 * w - 1)
    direction = (3 << d) * (1 + c * (1 - 4 * w))
    return origin % length, direction % length


def project(s, m, d, b, a, height):
    """Independent positive square pairs grouped by their rotation index."""
    group = 1 << (m - s)
    period = group >> d
    origin, direction = origin_and_step(a, s, m, d)
    inverse = pow(direction >> d, -1, period)
    limit = 3 << (m + b)
    fixed = 1 + ((2 + 3 * a) << s)
    mask = (1 << (s + d)) - 1
    odd = defaultdict(list)
    for x in range(1, isqrt(limit - 1) + 1, 2):
        if x % 3:
            odd[x * x & mask].append(x * x)
    result = defaultdict(set)
    c = 1 << (s - 2)
    for y in range(4, isqrt(limit - 1) + 1, 4):
        if not y % 3 or not y % (1 << (height + 2)):
            continue
        for square in odd[(fixed - y * y) & mask]:
            n = square + y * y
            if n >= limit:
                continue
            w = (n - 1) >> s
            j = (w - c * w * (2 * w - 1)) % group
            assert (j - origin) % (1 << d) == 0
            z = (((j - origin) >> d) * inverse) % period
            result[z].symmetric_difference_update([n])
    return result


def controls():
    rng = Random(307)
    tests = rows = entries = collisions = empty = matches = leaders = 0
    for s, m, d, b in ((9, 20, 1, 2), (9, 21, 1, 2)):
        period = 1 << (m - s - d)
        stride = 3 << m
        for a in range(1 << d):
            origin, direction = origin_and_step(a, s, m, d)
            for z in range(period):
                j = (origin + direction * z) % (period << d)
                first = 1 + ((2 + 3 * address(a, z, s, m, d)) << s)
                assert pow(1 + (1 << (s - 1)), 2 * j, 1 << m) == first % (1 << m)
                matches += 1
            for height in (1, LEVELS):
                table = project(s, m, d, b, a, height)
                # Include deliberate overlaps and a vanishing operator.
                examples = [
                    (1, [164, 227, 377, 1436, 1464, 1494, 1527], 7017473),
                    (5, [2, 332, 1098, 1572, 1659, 1842, 1950], 6330881),
                ]
                for case in range(5 + int(m == 21 and height == LEVELS)):
                    starts = [rng.randrange(period) for _ in range(LINES)]
                    step = rng.randrange(period)
                    if case == 0:
                        step = 0
                    if case == 1:
                        starts[2] = starts[0]
                    if case == 5:
                        # Chosen regressions with no mark in the initial interval.
                        step, starts, winner = examples[a]
                    support = operator_support(starts, step, period)
                    assert all(0 <= z < period for z in support)
                    expected = set()
                    for start in starts:
                        for i in range(WIDTH):
                            expected.symmetric_difference_update(
                                [(start + i * step) % period]
                            )
                    assert support == expected
                    if case == 5:
                        assert len(support) == LINES * WIDTH
                    collisions += len(support) < LINES * WIDTH
                    combined = set()
                    direct_set = set()
                    for z in support:
                        combined ^= table[z]
                        first = 1 + ((2 + 3 * address(a, z, s, m, d)) << s)
                        for j in range(1 << b):
                            n = first + j * stride
                            mark = (
                                sum(y % (1 << (height + 2)) != 0 for x, y in direct(n))
                                % 2
                            )
                            if mark:
                                direct_set.add(n)
                            entries += 1
                        rows += 1
                    assert combined == direct_set
                    if case == 5:
                        assert min(combined) == winner and certificate(winner, s)
                    tests += 1
                    if not combined:
                        empty += 1
                        continue
                    n = min(combined)
                    if n >= stride:
                        assert certificate(n, s) == bool(fmpz(n).is_prime())
                        leaders += 1
    assert min(tests, empty, collisions, leaders) > 0
    print(
        "Rotation identities, batches, rows, direct parity comparisons",
        matches,
        tests,
        rows,
        entries,
    )
    print(
        "Batches with overlaps, empty support or result, positive-label leaders",
        collisions,
        empty,
        leaders,
    )


def full_addresses():
    # A deterministic test of the address generator, separate from fresh draws.
    m = EXPONENT + 2
    bits = m - S - DEPTH
    rng = Random(947)
    before = process_time()
    a = mpz(rng.getrandbits(DEPTH))
    period = mpz(1) << bits
    mask = period - 1
    low_mask = (mpz(1) << DEPTH) - 1
    del period
    step = mpz(rng.getrandbits(bits))
    seen = checksum = 0
    for _ in range(LINES):
        z = mpz(rng.getrandbits(bits))
        for _ in range(WIDTH):
            # Keep the addresses streaming. Each output would take about 27 MB.
            u = address(a, z, S, m, DEPTH)
            assert 0 <= u and u.bit_length() <= m - S
            assert u & low_mask == a
            checksum ^= int(u % 1_000_003)
            seen += 1
            del u
            z = (z + step) & mask
    print(
        "Full-width addresses generated, checksum, CPU",
        seen,
        checksum,
        process_time() - before,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    ctx.prec = 140
    ctx.threads = 1
    started = process_time()
    bound()
    controls()
    full_addresses()
    print("Total Python CPU", process_time() - started)
