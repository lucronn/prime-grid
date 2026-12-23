"""Compare exact weighted prime searches with cyclic reductions of the same theta coefficients."""

from hashlib import sha256
from math import comb, isqrt, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_circle_certified import verify
from grid_radial_seed_bounds import discrepancy, step_distribution
from grid_radial_walk import saved_step
from grid_reciprocal_binary import ORDER, encode, power, roots
from grid_strip_holdout import small_primes

HEIGHT = 166_096_405
ROWS = 1536
COLUMNS = 4096
LENGTH_BITS = 30_000_000
SPLIT = 2**25
INERT = 2**20


def packed_read(flags):
    """Evaluate the binary position polynomial at xi and xi^3 by folding large blocks."""

    def evaluate(stride):
        bits = np.zeros(stride * (flags.size + 1), dtype=np.uint8)
        bits[stride::stride] = flags.ravel()
        value = int.from_bytes(np.packbits(bits, bitorder="little"), "little")
        while value.bit_length() > 23:
            span = 1 << (((value.bit_length() - 1) // 23).bit_length() - 1)
            high = value >> (23 * span)
            value ^= (high << (23 * span)) ^ (high << (5 * span)) ^ high
        return value

    return evaluate(1), evaluate(3)


def projected_length(length_bits, r, h):
    """Number of odd arguments after summing complete periods in characteristic two."""
    assert 3 <= r <= length_bits + 2
    return 1 << (r - 2 + (length_bits - r + 2) % h)


def small_projection():
    height, r, h = 11, 8, 5
    modulus = (2**h - 1) << r

    def table(d, nx, ny):
        counts = np.zeros(modulus, dtype=np.uint8)
        xs = np.arange(1, 2 * nx, 2, dtype=np.int64) ** 2
        for y in range(1, 2 * ny, 2):
            np.bitwise_xor.at(counts, (xs + d * y * y) % modulus, 1)
        return counts

    for d in (8, 16):
        full = table(d, 2**height, 2 ** (height - 2))
        short = table(
            d,
            projected_length(height, r, h),
            projected_length(height - 2, r - (d.bit_length() - 1), h),
        )
        assert np.array_equal(full, short)
        print("Projection check, d, bins and ones", d, len(full), int(full.sum()))


def direct(n, d):
    ys = np.arange(1, isqrt(n // d) + 1, 2, dtype=np.int64)
    squares = n - d * ys * ys
    xs = np.sqrt(squares).astype(np.int64)
    return int((xs * xs == squares).sum()) % 2


def controls():
    q, radius = 3271, 2**17
    width = 4
    assert q**3 > 2 * radius**2
    projected = []
    solved = prime_count = extra = lost = 0
    t0 = process_time()
    short = {}
    modulus = 2**9 * (2**10 - 1)
    assert projected_length(17, 9, 10) == 128
    for d in (8, 16):
        assert projected_length(15, 9 - (d.bit_length() - 1), 10) == 32
        short[d] = np.zeros(modulus, dtype=np.uint8)
        for x in range(1, 256, 2):
            for y in range(1, 64, 2):
                short[d][(x * x + d * y * y) % modulus] ^= 1
    samples = []
    for y in range(19 * radius // 20 | 1, radius, 2):
        residue = fmpz((2 * y * y - 1) % q)
        if residue.jacobi(q) != 1:
            continue
        z = int(residue.sqrtmod(q))
        while z % 8 != 5:
            z += q
        labels = [2 * y * y - (z + 8 * q * i) ** 2 for i in range(width)]
        if min(labels) > radius**2 and z + 8 * q * (width - 1) < y:
            samples.append((y, labels))
        if len(samples) == 256:
            break
    assert len(samples) == 256
    t1 = process_time()
    flags = [[direct(n, 16 if y % 4 == 1 else 8) for n in labels] for y, labels in samples]
    t2 = process_time()
    checks = [[bool(fmpz(n).is_prime()) for n in labels] for _, labels in samples]
    t3 = process_time()
    for (y, labels), marks, primes in zip(samples, flags, checks, strict=True):
        d = 16 if y % 4 == 1 else 8
        found = [i for i, m in enumerate(marks) if m]
        read = packed_read(np.array(marks))
        assert read == encode([i + 1 for i in found])
        if len(found) <= 2:
            assert roots(*read) == tuple(sorted(power(2, i + 1) for i in found))
            solved += 1
        for n, mark, prime in zip(labels, marks, primes, strict=True):
            assert n % q == 1 and n % 16 == 9 and n < q**3
            predicted = int(short[d][n % modulus])
            projected.append(predicted)
            if prime:
                assert mark and any(verify(n, [q], base) for base in range(2, 12))
                prime_count += 1
                lost += 1 - predicted
            elif mark:
                extra += 1
                assert fmpz(n).is_square() or sum(int(k % 2) for p, k in fmpz(n).factor()) == 1
    assert (prime_count, extra, solved, sum(projected), lost) == (132, 27, 252, 46, 128)
    print(
        "Small positions, primes, extra marks, rows decoded",
        len(projected),
        prime_count,
        extra,
        solved,
    )
    print("Projected ones, primes missed", sum(projected), lost)
    print(
        "Small setup, theta and direct CPU ms",
        *[round(1e3 * t, 3) for t in (t1 - t0, t2 - t1, t3 - t2)],
    )


def product(numbers):
    values = [fmpz(prod(map(int, numbers[i : i + 128]))) for i in range(0, len(numbers), 128)]
    while len(values) > 1:
        if len(values) % 2:
            values.append(fmpz(1))
        values = [values[i] * values[i + 1] for i in range(0, len(values), 2)]
    return values[0]


def wheel():
    primes = np.fromiter(small_primes(SPLIT), dtype=np.int64)[1:]
    mask = (primes % 8 == 1) | (primes % 8 == 7)
    split = primes[mask]
    inert = primes[~mask & (primes <= INERT)]
    assert (len(split), len(inert)) == (1031727, 41021)
    modulus = product(split) * product(inert)
    numerator = product(split - 1) ** 2 * product(inert * inert - 1)
    density = arb(numerator) / arb(modulus) ** 2
    print("Wheel bits, density", modulus.bit_length(), density)
    assert modulus.bit_length() == 24954690 and modulus % ORDER == 0
    return modulus, density


def sieve_bound(density, length_bits, extra_bits):
    """Upper probability on a progression with extra odd factors in its step."""
    two = arb(2)
    t = length_bits // 2 - 100
    logt = t * two.log()
    character = (1 + two.sqrt()).log() / two.sqrt()
    loss = (arb(HEIGHT + 1 + 2 * extra_bits) / (25 * SPLIT)).exp()
    g = (character * logt - 10) * density * (1 - two**-490) * (1 - 1 / arb(INERT)) / (2 * loss)
    upper = 1 / g + two ** (2 * t - length_bits) * (1 + logt) ** 2
    print("Sieve length bits, G, conditional prime upper", length_bits, g, upper)
    return upper


def estimates(density):
    two = arb(2)
    log2 = two.log()
    log_x = 2 * HEIGHT * log2
    log_high = log_x + log2
    assert 100000000 * arb(10).log() < log_x < log_high < 100000001 * arb(10).log()
    step_bits = 216697 * 512
    assert 3 * 216697 * 511 > 2 * HEIGHT + 1
    modulus_bits = step_bits + 24954690 + 3
    assert modulus_bits + LENGTH_BITS + 13 < HEIGHT - 190000
    assert modulus_bits + 400000 + 500500 + 29200000 < HEIGHT - 110
    sampler = step_distribution(arb("0.85")) + discrepancy(arb("0.85"))
    assert sampler < two**-38
    character = (1 + two.sqrt()).log() / two.sqrt()
    area = character / 2
    low = arb("0.99999") / (area * density * log_high)
    high = arb("1.00001") / (area * density * log_x)

    second = sieve_bound(density, LENGTH_BITS, 0)
    observed = sieve_bound(density, 29200000, 500500)
    assert second < arb("0.000003619") and observed < arb("0.0000038")
    assert 14 * observed + two**-80 < arb("0.00005212")
    single = COLUMNS * low - COLUMNS * (COLUMNS - 1) * high * second - two**-1000
    empty = 1 - COLUMNS * high
    assert 0 < single < 1 and 0 < empty < 1
    success = ROWS * single * empty ** (ROWS - 1) + comb(ROWS, 2) * single**2 * empty ** (ROWS - 2)
    # False positives relative to X/(8 phi(q) log(2X)).
    log_rest = log_x - (step_bits + 204) * log2
    small = 2 * log_high / log_rest * ((arb(3) / INERT).exp() - 1)
    tail = two**-100 * ((100 * log2 + 1) ** 2 + 2 * (100 * log2 + 1) + 2) * 2
    large = (
        8
        * log_high
        * (tail + 2 * two ** (step_bits + HEIGHT + 1 - 2 * HEIGHT) * (1 + log_high) ** 2)
    )
    assert large < two**-50
    error = ROWS * COLUMNS * high * (small + large)
    lower = success - error - sampler - two**-470
    print("Prime marginals, row singleton lower in mean, empty lower", low, high, single, empty)
    print("One or two, false mark risk, success lower", success, error, lower)
    assert lower > arb("0.50611")


def lookup(d):
    """Match the short square lists once for all targets congruent to 1 modulo ORDER."""
    assert projected_length(HEIGHT, 21, 23) == projected_length(HEIGHT, 21, 46) == 2**19
    for h in (23, 46):
        assert projected_length(HEIGHT - 2, 21 - (d.bit_length() - 1), h) == 2**17
    x2 = np.arange(1, 2**20, 2, dtype=np.int64) ** 2
    dy2 = d * np.arange(1, 2**18, 2, dtype=np.int64) ** 2
    order = np.argsort(x2 % ORDER)
    residues = x2[order] % ORDER
    wanted = (1 - dy2) % ORDER
    first = np.searchsorted(residues, wanted)
    count = np.searchsorted(residues, wanted, side="right") - first
    indices = np.repeat(first + count - count.cumsum(), count) + np.arange(count.sum())
    values = x2[order[indices]] + np.repeat(dy2, count)
    assert np.all(values % ORDER == 1) and np.all(values < 2**41)
    selected = values[values % 16 == 9]
    bins = np.bincount((selected - 1) // ORDER, minlength=2**18)
    assert len(bins) == 2**18
    print(
        "d, pairs, occupied and odd bins",
        d,
        len(selected),
        np.count_nonzero(bins),
        int((bins % 2).sum()),
    )
    return bins


def fixed_parameters(wheel_modulus):
    q = saved_step()
    step = q * wheel_modulus
    assert step.bit_length() == 135807575 and step % ORDER == 0
    radius = fmpz(1) << HEIGHT
    k = (fmpz(1) << LENGTH_BITS) + 1
    y0 = 1 + 2 * step * ((9 * radius) // (20 * step))
    z0 = 1 + 4 * step + 8 * step * (radius // (16 * step))
    ymax = y0 + 2 * step * (ROWS - 1)
    zmax = z0 + 8 * step * (ROWS - 1 + (COLUMNS - 1) * k)
    assert zmax < y0 and 2 * y0 * y0 - zmax * zmax > radius**2
    assert 2 * ymax * ymax - z0 * z0 < 2 * radius**2
    assert y0 % 2 == 1 and z0 % 8 == 5 and y0 % step == z0 % step == 1
    return step, y0, z0, k, radius


def fixed_grid(wheel_modulus):
    step, y0, z0, k, radius = fixed_parameters(wheel_modulus)

    def labels(modulus):
        y = (
            int(y0 % modulus) + 2 * int(step % modulus) * np.arange(ROWS, dtype=np.int64)
        ) % modulus
        z = (
            int(z0 % modulus) + 8 * int(step % modulus) * np.arange(ROWS, dtype=np.int64)
        ) % modulus
        stride = int((8 * step * k) % modulus)
        return y, z, stride

    y, z, stride = labels(2**21)
    other = 2**23 + 1
    large_y, large_z, large_stride = labels(other)
    columns = np.arange(COLUMNS, dtype=np.int64)
    reads = np.zeros((ROWS, COLUMNS), np.uint8)
    for d in (8, 16):
        table = lookup(d)
        reps = active = marks = 0
        for r in np.flatnonzero(y % 4 == (1 if d == 16 else 3)):
            # The short sum is 1 + v*ORDER, with v determined by the low 21 bits.
            v = (1 - 2 * y[r] ** 2 + ((z[r] + stride * columns) % (2**21)) ** 2) % (2**21)
            valid = v < 2**18
            ids = v[valid]
            counts = table[ids]
            reads[r, valid] = counts % 2
            reps += int(counts.sum())
            active += int(np.count_nonzero(counts))
            marks += int(reads[r].sum())
            # The 46-bit odd part contains 2^23+1 as a second coprime factor.
            extended = (large_z[r] + large_stride * columns[valid]) % other
            assert np.all((2 * large_y[r] ** 2 - extended**2 - 1 + 2 * ids) % other)
        print("d, grid reps, nonempty and odd", d, reps, active, marks)
    digest = sha256(np.packbits(reads, bitorder="little")).hexdigest()
    assert digest == "430efd72fa87cd34d5788134c692492099441532fc991292837c97ab908053fc"
    read = packed_read(reads)
    print(
        "Positions, cyclic hits, digest, field words and roots",
        reads.size,
        int(reads.sum()),
        digest,
        read,
        roots(*read),
    )

    assert read == encode([383457, 4906994])
    assert roots(*read) == tuple(sorted(power(2, j) for j in (383457, 4906994)))
    composite_grid(step, y0, z0, k, radius)


def composite_grid(qp, y0, z0, k, radius):
    """Preserve all cyclic reads in the tested family while forcing one inert prime."""
    prime = 33554503
    square = prime * prime
    root = 1070562321361963
    assert fmpz(prime).is_prime() and prime % 8 == 7 and root**2 % square == 2
    period = (fmpz(1) << 400000) * fmpz(prod((1 << i) - 1 for i in range(1, 1001)))
    assert period.bit_length() == 900499
    assert period % prime and qp % prime
    shift = 8 * qp * period
    inverse = pow(int(shift % square), -1, square)
    # Use the same slope in every row, and make Y_r a unit for every r.
    delta_y = int((2 * qp - y0) % square) * inverse % square
    new_y = y0 + shift * delta_y
    delta_z = int((root * new_y + prime - z0) % square) * inverse % square
    new_z = z0 + shift * delta_z
    delta_slope = int(((2 * root - 8) * qp) % square) * inverse % square
    slope = 8 * qp + shift * delta_slope
    delta_k = -int(k % square) * pow(int(period % square), -1, square) % square
    new_k = k + period * delta_k
    assert 2**LENGTH_BITS <= new_k < 2 ** (LENGTH_BITS + 1) and new_k % square == 0
    assert (
        (new_y - y0) % period
        == (new_z - z0) % period
        == (slope - 8 * qp) % period
        == (new_k - k) % period
        == 0
    )
    assert new_y % qp == new_z % qp == 1 and new_y % 2 == 1 and new_z % 8 == 5
    ymax = new_y + 2 * qp * (ROWS - 1)
    zmax = new_z + slope * (ROWS - 1) + 8 * qp * new_k * (COLUMNS - 1)
    assert zmax < new_y and 2 * new_y**2 - zmax**2 > radius**2
    assert 2 * ymax**2 - new_z**2 < 2 * radius**2
    yres, zres = int(new_y % square), int(new_z % square)
    dy, dz = int(2 * qp % square), int(slope % square)
    for i in range(ROWS):
        y = (yres + dy * i) % square
        z = (zres + dz * i) % square
        assert y % prime and (z - root * y - prime) % square == 0
        value = (2 * y * y - z * z) % square
        assert value % prime == 0 and value != 0
    print("Composite grid, period bits, common divisor, rows", period.bit_length(), prime, ROWS)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.prec = 130
    ctx.threads = 1
    started = process_time()
    small_projection()
    controls()
    wheel_modulus, density = wheel()
    estimates(density)
    fixed_grid(wheel_modulus)
    print("CPU seconds", round(process_time() - started, 3))
