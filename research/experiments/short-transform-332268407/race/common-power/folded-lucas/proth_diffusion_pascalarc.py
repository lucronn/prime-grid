"""Isolated Gray coefficients for a wheel of 2^23 eligible prime candidates."""

from random import Random
from time import process_time

import gmpy2 as gmp
import numpy as np
from flint import arb, ctx, fmpz

from grid_inspector_mersenne_arcscan import floor_sum
from grid_parallel_pelldisklead import address
from grid_parallel_pelldisklowrank import gray
from grid_parallel_pelldiskmix import advance, expand, intervals
from grid_parallel_pelldiskreversebound import (
    excess,
    predicted_rows,
    reverse_step,
    row_maxima,
)
from grid_parallel_pelldisksecond import predecessors
from proth_diffusion_pascalwheel import EXPONENT, LIMIT, Grid, S, certificate, wheel
from proth_diffusion_slope import direct

LEVELS = 28
WIDTH = 1 << 23
HEIGHT = EXPONENT + 60
R = S - 2
LENGTH_BITS = 166_789_890
SQUARE_BITS = HEIGHT + 1 - 2 * R
GUARD = EXPONENT + 26
PHASE_BITS = 112
WORD_BITS = 64


def probability():
    """Apply the wheel estimates to a longer line and the second count inequality."""
    m = EXPONENT
    assert m == 332_192_807 and S == 117_000_001
    assert LENGTH_BITS == m + 1 - S - 48_402_917
    assert WIDTH < LIMIT and LENGTH_BITS % 2 == 0
    assert (4 * pow(2, LENGTH_BITS, 3) + 1) * pow(2, S, 3) % 3 == 1
    ratio = 5 + 3 * arb(WIDTH) * (1 + arb(1) / 1024)
    log2 = arb(2).log()
    assert ratio < 2**25 and 3 * S - 1 > m + 27
    assert (m + 3) * log2 > 100_000_000 * arb(10).log()
    radius = (m + 28) // 2
    assert S + 48_402_918 + 25 < radius
    assert radius + 30 + 100 + 1000 < LENGTH_BITS
    assert 3 * R > HEIGHT + 1 and HEIGHT - GUARD == 34
    assert SQUARE_BITS == 98_192_870 < LENGTH_BITS
    v = (GUARD - 2 * R - 3) // 2
    assert v == 49_096_416
    slack = arb(2) ** -1000
    low = 1 / (arb(".032401") * (m + 27) * log2) - slack
    high = 1 / (arb(".032396") * (m + 3) * log2) + slack
    pairs = WIDTH * (WIDTH - 1) * (high**2 + slack)
    any_prime = (4 * WIDTH * low - pairs) / 6
    rate = 1 / (arb(".032396") * (m + 3 - 100) * log2)
    false = WIDTH * (rate / LIMIT + arb(2) ** -50) + slack
    miss = WIDTH * (arb(2) ** -34 + arb(2) ** (-v - 1))
    print(
        "Mean bounds, factorial pair ceiling, any prime",
        WIDTH * low,
        WIDTH * high,
        pairs,
        any_prime,
    )
    print("Full composite marks, isolation loss", false, miss)
    for levels in (27, LEVELS, 36):
        tail = arb.pi() * ratio * arb(".955") / (9 * (1 << levels)) + slack
        floor = any_prime - false - miss - tail
        print("Levels, missing points, first-mark selection floor", levels, tail, floor)
        if levels == LEVELS:
            assert floor > arb(".50704740")


def odd_rows(height, levels, step=advance):
    """Inject t^(2*4^a) at odd levels. No delayed terms remain at the cut."""
    assert 2 * levels <= height
    rows = [0]
    for i in range(height):
        if i % 2 and i < 2 * levels:
            rows[0] ^= 2
        rows = step(rows)
    return rows


def parity(number, levels):
    return sum(y % (4 << levels) != 0 for _, y in direct(number)) % 2


def location(k, square, height, r):
    """Use only k and its square modulo 2P to recover the row and degree."""
    orientation, x = divmod(square, type(k)(1) << height)
    assert orientation in (0, 1) and 2 * x > 3 * k and k % 2 == 0
    d = x - k
    # The quotient is the high part of the square after dropping r low zeros.
    weight = d - 1 - (((d >> r) ** 2) >> (height - 2 * r))
    mask = gray(d - 1) ^ (orientation << (height - 1))
    degree, rem = divmod(weight - mask.bit_count(), 2)
    assert degree >= 0 and not rem
    return mask, degree


def small_tables():
    """Compare the whole isolated region with direct circle counts."""
    checks = marks = empty = 0
    for height in range(4, 14):
        levels = height // 2
        rows = odd_rows(height, levels)
        if height <= 9:
            assert rows == odd_rows(height, levels, expand)
        for number in range(17, 8 << height, 24):
            where = address(number, height)
            if where is None:
                continue
            row, degree = where
            bit = (rows[row] >> degree) & 1
            assert bit == parity(number, levels)
            assert rows[row] % (1 << degree) == 0
            checks += 1
            marks += bit
            empty += not rows[row]
    print("Isolated bits, marks, entirely empty rows", checks, marks, empty)


def small_grids():
    """Read actual short lines using the low square and the common weight formula."""
    height = 15
    size = 1 << height
    counts = [0, 0]
    accepted = rejected = hits = tested = checked = chains = 0
    prep = read = brute = prove = 0.0
    for levels in (1, 2, height // 2):
        start = process_time()
        rows = odd_rows(height, levels)
        prep += process_time() - start
        for grid in (Grid(7, 1, 16, 4, 16), Grid(7, 5, 4, 4, 4), Grid(8, 1, 8, 3, 8)):
            r = grid.s - 2
            assert 3 * r >= height
            for u in range(grid.length):
                for v in range(grid.slopes):
                    word = grid.indices(u, v)
                    first, step = word.start << r, word.step << r
                    squares = quadratic(first, step, height + 1)
                    costs = [w << r for w in word]
                    numbers = [1 + 4 * k for k in costs]
                    start = process_time()
                    bits = [parity(n, levels) for n in numbers]
                    brute += process_time() - start
                    start = process_time()
                    flags = [certificate(n, grid.s) for n in numbers]
                    prove += process_time() - start
                    assert flags == [bool(fmpz(n).is_prime()) for n in numbers]
                    tested += grid.width
                    start = process_time()
                    selected = []
                    for t, k in enumerate(costs):
                        square = int(value(squares, t)) % (2 * size)
                        if 2 * (square % size) <= 3 * k:
                            continue
                        mask, degree = location(k, square, height, r)
                        selected.append((t, mask, degree, rows[mask] >> degree & 1))
                    read += process_time() - start
                    if len(selected) == grid.width:
                        accepted += 1
                        leader = next((t for t, _, _, bit in selected if bit), None)
                        assert leader == next(
                            (t for t, bit in enumerate(bits) if bit), None
                        )
                        hits += leader is not None
                    else:
                        rejected += 1
                    for t, mask, degree, bit in selected:
                        k = costs[t]
                        assert (mask, degree) == address(numbers[t], height)
                        assert bit == bits[t] and mask % (1 << (r - 1)) == 0
                        counts[(k * k >> height) & 1] += 1
                        checked += 1
                        j = (k - k * k) % (2 * size)
                        j = min(j, 2 * size - 1 - j)
                        assert gray(j) == mask
                        if 2 * ((k * k) % (size // 2)) > 3 * k:
                            parent = min(j, size - 1 - j)
                            assert list(predecessors(size, j, k)) == [(0, parent, k)]
                            chains += 1
    assert min(*counts, accepted, rejected, hits, chains) > 0
    print("Short grids accepted, rejected, nonempty accepted", accepted, rejected, hits)
    print(
        "Certificates, addresses, orientations, unique parents",
        tested,
        checked,
        counts,
        chains,
    )
    print(
        "CPU for shared tables, reads, direct counts, certificates",
        prep,
        read,
        brute,
        prove,
    )


def quadratic(first, step, bits):
    """Three coefficients of the square, reduced separately to the low bits."""
    first = gmp.f_mod_2exp(first, bits)
    step = gmp.f_mod_2exp(step, bits)
    return tuple(gmp.f_mod_2exp(x, bits) for x in (first**2, 2 * first * step, step**2))


def value(coefficients, t):
    constant, linear, square = coefficients
    return constant + t * (linear + t * square)


def phases(coefficients, bits, width):
    """Lower endpoints in 64-bit turns, accurate to less than two units modulo one."""
    assert bits >= PHASE_BITS and width <= WIDTH
    a, b, c = [int(x >> (bits - PHASE_BITS)) for x in coefficients]
    for start in range(0, width, 1 << 16):
        t = np.arange(start, min(width, start + (1 << 16)), dtype=np.uint64)
        square = t * t
        carry = np.zeros_like(t)
        for shift in range(0, PHASE_BITS - WORD_BITS, 16):
            carry += (a >> shift) & 65535
            carry += t * ((b >> shift) & 65535)
            carry += square * ((c >> shift) & 65535)
            carry >>= 16
        # Unsigned wrap in the high word implements reduction modulo 2^64.
        carry += a >> 48
        carry += t * (b >> 48)
        carry += square * (c >> 48)
        yield start, carry


def check_phases():
    rng = Random(116)
    checked = wrapped = 0
    for bits in (112, 127, 256, 4093):
        first, step = rng.getrandbits(bits), rng.getrandbits(bits)
        coeff = quadratic(first, step, bits)
        for start, block in phases(coeff, bits, 2048):
            for i, estimate in enumerate(block):
                true = ((first + (start + i) * step) ** 2 % (1 << bits)) >> (bits - 64)
                assert (true - int(estimate)) % (1 << 64) in (0, 1)
                checked += 1
        for t in (0, 1, WIDTH // 2, WIDTH - 1):
            assert value(coeff, t) % (1 << bits) == (first + t * step) ** 2 % (
                1 << bits
            )
    # A truncated quadratic just below one turn must be resolved at the boundary.
    coeff = (gmp.mpz(1) << 143, gmp.mpz((1 << 143) - 1), gmp.mpz(0))
    for _, block in phases(coeff, 144, 4):
        assert int(block[1]) == 2**64 - 1
        wrapped += 1
    assert scan(coeff, 144, 4, 34) is None
    # The lower estimate falls just under the guard but the exact phase clears it.
    step = (1 << 144) - 1
    first = (1 << 144) + (1 << (144 - 35)) + 1
    coeff = tuple(map(gmp.mpz, (first % (1 << 144), step, 0)))
    assert scan(coeff, 144, 2, 34)[:3] == (2, 0, 1)
    print("Independent phase checks, wrap controls", checked, wrapped)


def scan(coefficients, bits, width, guard_bits):
    """Find all orientations and the lowest common cut certified by the guard."""
    cutoff = 1 << (63 - guard_bits)
    half = 1 << 63
    upper = lower = fallback = 0
    deepest = 0
    checksum = 0
    for start, block in phases(coefficients, bits, width):
        low = block & (half - 1)
        uncertain = (low < cutoff) | (low == half - 1)
        for offset in np.flatnonzero(uncertain):
            t = start + int(offset)
            phase = int(gmp.f_mod_2exp(value(coefficients, t), bits) >> (bits - 64))
            block[offset] = phase
            if phase % half < cutoff:
                return None
            fallback += 1
        high_count = int((block >> 63).sum())
        upper += high_count
        lower += len(block) - high_count
        checksum ^= int(np.bitwise_xor.reduce(block))
        # Every possible rounded value must have a nonzero bit above the guard.
        for endpoint in (block, block + np.uint64(1)):
            mask = (endpoint & (half - 1)) >> (63 - guard_bits)
            if np.any(mask == 0):
                deepest = guard_bits
            else:
                deepest = max(deepest, int((mask & -mask).max()).bit_length())
    return lower, upper, fallback, checksum, guard_bits - deepest


def near_count(count, modulus, step, first, radius):
    """Count visits within an inclusive radius of zero in a cyclic interval."""
    assert 0 <= 2 * radius < modulus
    return floor_sum(count, modulus, step, first + radius) - floor_sum(
        count, modulus, step, first - radius - 1
    )


def separation(first, step, height, gap_bits):
    """Three counts cover all endpoints and all unordered pairs of folded rows."""
    bits = height + 1 - R
    assert 64 < bits <= LENGTH_BITS - 10 and height + 1 <= 2 * R
    assert 2 * (height - gap_bits) >= EXPONENT + 26
    turn = 1 << 64
    a = int(gmp.f_mod_2exp(first, bits) >> (bits - 64))
    b = int(gmp.f_mod_2exp(step, bits) >> (bits - 64))
    radius = (1 << (63 - gap_bits)) + 2 * WIDTH
    return (
        near_count(WIDTH, turn // 2, b, a, radius),
        near_count(WIDTH - 1, turn, b, b, radius),
        near_count(2 * WIDTH - 3, turn, b, 2 * a + b, radius),
    )


def check_cuts():
    """Compare the linear endpoint tests and the exact reverse rows at short cuts."""
    counts = pairs = requests = 0
    for modulus in (32, 64, 256):
        for start in range(0, 2 * modulus, 11):
            for step in range(0, modulus, 5):
                radius = modulus // 8
                hits = sum(
                    min((start + i * step) % modulus, -(start + i * step) % modulus)
                    <= radius
                    for i in range(23)
                )
                assert near_count(23, modulus, step, start, radius) == hits
                counts += 1
    for h in range(8, 14):
        size = 1 << h
        for k in range(4, size // 2, 36):
            top = address(1 + 4 * k, h)
            if top is None:
                continue
            start = intervals(top[0])[0]
            pending = {(start, k)}
            for level in range(h - 1, max(1, h - 7), -1):
                width = 1 << level
                pending = reverse_step(2 * width, pending)
                phase = start % (2 * width)
                place = min(phase, 2 * width - 1 - phase)
                assert row_maxima(pending) == predicted_rows(k, place, width)
                for i, _ in pending:
                    assert abs(i - place) * min(place, width - 1 - place) < k
                pairs += 1
                requests += len(pending)
    print("Cyclic counts, exact reverse cuts, terms", counts, pairs, requests)


def tail_separation(step):
    """One rounded cyclic count covers the degrees at all smaller cuts."""
    a = int(gmp.f_mod_2exp(step, R) >> (R - 64))
    radius = (1 << 40) + WIDTH
    hits = near_count(WIDTH - 1, 1 << 64, a, a, radius)
    assert hits == 0
    window_bits = 2 * R - 166_096_446 - 1 - 24 - 2
    assert window_bits == 67_903_525
    assert 2 * R - 166_096_455 - 1 - 40 - 2 == 67_903_500
    assert 166_096_455 + 1 < 1 << 28
    print("Slope word, near gaps, control degree-window exponent", a, hits, window_bits)


def check_tail_offsets():
    """Compare the exact possible endpoints of each row for two different labels."""
    rng = Random(163)
    tests = reflected = 0
    for r in (9, 11, 14):
        for level in range(1, 2 * r - 6):
            width = 1 << level
            modulus = 1 << (2 * r - level - 1)
            for _ in range(60):
                first, shift = rng.randrange(1 << (r + 4)), rng.randrange(1 << r)
                if min(shift, (1 << r) - shift) < (1 << (r - 3)):
                    continue
                index = rng.randrange(width)
                readings = []
                for word in (first, first + shift):
                    k = word << r
                    phase = k % (2 * width)
                    place = min(phase, 2 * width - 1 - phase)
                    reflected += phase >= width
                    n = (k - place * (place + 1)) // (2 * width)
                    assert (n - (k + width) // (2 * width)) % modulus == 0
                    # The ceiling a + tail from the excess formula, including
                    # the cases where this formal degree is below zero.
                    b = k - excess(index, place, width)
                    power, rem = divmod(
                        b
                        + index * (width - 1 - index)
                        - width * gray(index).bit_count(),
                        2 * width,
                    )
                    assert rem == 0
                    readings.append(power)
                distance = (readings[1] - readings[0]) % modulus
                assert min(distance, modulus - distance) >= modulus // 8 - 1 - level
                tests += 1
    print("Endpoint separations, reflected places", tests, reflected)


def shared_cuts(first, step):
    top = 166_096_455
    assert separation(first, step, 166_096_446, 29) == (0, 0, 0)
    assert separation(first, step, top, 38) == (0, 0, 0)
    assert 2 * (top - 38) == EXPONENT + 27
    assert top + 166_096_351 == EXPONENT - 1
    assert 166_096_446 + 166_096_360 == EXPONENT - 1
    assert 2 * 166_096_403 + 4 == EXPONENT + 3
    assert 2 * 166_096_403 + 2 == EXPONENT + 1
    for h in range(166_096_442, top + 1):
        gap_bits = h - 166_096_417
        result = separation(first, step, h, gap_bits)
        if not any(result):
            print(
                "First passing separation in sweep, certified reverse layers",
                h,
                HEIGHT - h,
            )
            break


def full():
    """Exercise the full-size indexing on one reproducible control draw."""
    rng = Random(947)
    start = process_time()
    wheel_value = gmp.primorial(LIMIT) // 6
    length = gmp.mpz(1) << LENGTH_BITS
    u = gmp.mpz(rng.getrandbits(LENGTH_BITS))
    v = gmp.mpz(rng.getrandbits(LENGTH_BITS - 10))
    # Only the low bits of the two large linear coefficients enter the scan.
    first = (4 * length + 1 + 3 * u) * wheel_value
    del u
    step = 3 * (length + v) * wheel_value
    del wheel_value, length, v
    assert first % 3 * pow(2, S, 3) % 3 == 1 and step % 3 == 0
    assert (first << S).bit_length() > EXPONENT + 3
    assert (first + (WIDTH - 1) * step).bit_length() + S <= EXPONENT + 27
    built = process_time()
    squares = quadratic(first, step, SQUARE_BITS)
    prepared = process_time()
    result = scan(squares, SQUARE_BITS, WIDTH, HEIGHT - GUARD)
    elapsed = process_time()
    assert result and sum(result[:2]) == WIDTH
    print(
        "Full orientations, exact fallbacks, phase checksum, additional cuts", *result
    )
    print(
        "CPU setup, three products, shared scan",
        built - start,
        prepared - built,
        elapsed - prepared,
    )
    checks = 0
    for t in (0, 1, 32767, WIDTH // 2 + 77, WIDTH - 1):
        w = gmp.f_mod_2exp(first + step * t, SQUARE_BITS)
        assert gmp.f_mod_2exp(value(squares, t) - w**2, SQUARE_BITS) == 0
        checks += 1
    print("Independent full reduced squares", checks)
    shared_cuts(first, step)
    tail_separation(step)
    del step, w
    k = first << R
    del first
    square = squares[0] << (2 * R)
    del squares
    start = process_time()
    mask, degree = location(k, square, HEIGHT, R)
    assert gmp.bit_scan1(mask) >= R - 1
    d = gmp.f_mod_2exp(square, HEIGHT) - k
    j = d - 1 if not square.bit_test(HEIGHT) else (gmp.mpz(1) << HEIGHT) - d
    assert gray(j) == mask
    weight = 2 * degree + mask.bit_count()
    for p in (1_000_003, 1_000_033, 1_000_037):
        index = j % p
        assert (
            (weight - index) % p * pow(2, HEIGHT, p) + index * (index + 1) - k % p
        ) % p == 0
    print(
        "First row and degree bit lengths, low Gray zeros, CPU",
        mask.bit_length(),
        degree.bit_length(),
        gmp.bit_scan1(mask),
        process_time() - start,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("This replay needs assertions")
    ctx.threads = 1
    ctx.prec = 140
    started = process_time()
    probability()
    small_tables()
    small_grids()
    check_phases()
    check_cuts()
    check_tail_offsets()
    wheel()
    full()
    print("Python CPU", process_time() - started)
