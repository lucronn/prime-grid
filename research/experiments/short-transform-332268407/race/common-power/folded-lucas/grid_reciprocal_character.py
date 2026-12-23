"""Exact multiplicative character moments for one translated prime grid."""
from math import gcd, isqrt, lcm, prod
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from grid_reciprocal_binary import DEGREE, ORDER, encode, field_checks, roots as decode
from grid_reciprocal_conic import read as conic_read
from grid_reciprocal_flat import N, SMALL_Y, T
from grid_reciprocal_series import levels, strip_read
from grid_reciprocal_strip_bounds import COUNT, ROWS


# Reduced grid. The local generators are for 3, 5, 7, 11^2, 13.
WIDTH, SAMPLE = 4, 8
Q, WHEEL, COLUMN = 13, 2310, 11
STEP = Q*WHEEL
LIMIT = (WIDTH+1)*STEP
MODULUS = COLUMN*STEP
AXES = (2, 4, 6, 110, 12)
SIZE = prod(AXES)
EXPONENT = lcm(*AXES)
FIELD, ROOT = 2_704_021, 343_638


def full_bounds():
    """Column invertibility in characteristic two, real dominance and group rank."""
    field_checks()
    k = 10_007
    assert 2*(T+1) < k < SMALL_Y and fmpz(k).is_prime()
    assert T == 5000 and COUNT == ROWS*T == 5_500_000
    assert gcd(3*T*k, ORDER) == 1 and COUNT < ORDER
    ratio = arb("1.01")
    assert ratio**23 < 1+ratio**5 and ratio**T-1 > (ratio+1)/(ratio-1)
    assert N == 332_192_810 and k/(arb("33.575")*(1+arb(2)**-492)) > 256
    assert k/(arb("33.575")*(1+arb(2)**-492)*ROWS) > arb(1)/4
    print("Character count and binary bilinear rank exceed 2^", N+8, N-2)


def setup():
    """CRT ordering of the units and the exact local character matrices."""
    assert fmpz(FIELD).is_prime() and (FIELD-1) % EXPONENT == 0 and EXPONENT == 660
    assert pow(ROOT, EXPONENT, FIELD) == 1
    assert all(pow(ROOT, EXPONENT//p, FIELD) != 1 for p in (2, 3, 5, 11))
    assert fmpz(MODULUS).euler_phi() == SIZE and 2*LIMIT < MODULUS
    assert max(AXES)*FIELD**2 < 2**63 and SIZE*FIELD < 2**53
    units = np.flatnonzero(np.gcd(np.arange(MODULUS), MODULUS) == 1)
    logs, matrices = [], []
    for n, generator, order in zip((3, 5, 7, 121, 13), (2, 2, 3, 2, 2), AXES, strict=True):
        cycle = [pow(generator, j, n) for j in range(order)]
        assert len(set(cycle)) == order == fmpz(n).euler_phi()
        table = np.full(n, -1, dtype=np.int64)
        table[cycle] = np.arange(order)
        logs.append(table[units % n])
        powers = np.array([pow(ROOT, j*EXPONENT//order, FIELD) for j in range(order)])
        indices = np.arange(order)
        matrices.append(powers[np.outer(indices, indices) % order])
    values = np.zeros(AXES, dtype=np.int64)
    values[tuple(logs)] = units
    assert np.all(values)
    coordinates = np.full(MODULUS, -1, dtype=np.int64)
    coordinates[units] = np.ravel_multi_index(tuple(logs), AXES)
    return values, coordinates, matrices


def transform(data, matrices):
    """Exact forward transform, with no division, on the product of cyclic groups."""
    for axis, matrix in enumerate(matrices):
        rows = np.moveaxis(data, axis, -1)
        data = np.moveaxis((rows @ matrix) % FIELD, -1, axis)
    return data


def character_moments(units, matrices):
    """Two interval transforms per dyadic block. Subtract squares via chi^2."""
    double = np.ix_(*(2*np.arange(s) % s for s in AXES))
    moments = np.zeros(AXES, dtype=np.int64)
    start = 1
    while start**2 < LIMIT:
        stop = (LIMIT-1)//start
        left = (start <= units) & (units < 2*start) & (units <= stop)
        right = (2*start <= units) & (units <= stop)
        first = transform(left.astype(np.int64), matrices)
        second = transform(right.astype(np.int64), matrices)
        moments += first*first - first[double] + 2*first*second
        moments %= FIELD
        start *= 2
    return moments


def shift(coefficients, steps):
    """Multiply by X^steps, using X^23 = X^5 + 1 over the coefficient ring."""
    result = coefficients
    for _ in range(steps):
        result = np.roll(result, 1, axis=-1)
        result[..., 5] += result[..., 0]
    return result % FIELD


def four_terms(base, phases, h):
    """Evaluate the length-four geometric polynomial by doubling twice."""
    assert WIDTH == 4
    first = phases*shift(base, h) % FIELD
    pair = (first + phases*shift(first, h)) % FIELD
    return (pair + (phases*phases % FIELD)*shift(pair, 2*h)) % FIELD


def row_reads(starts, moments, coordinates, matrices):
    """Project the moments directly into the two words, without computing label counts."""
    assert len(starts) == SAMPLE and DEGREE == 23
    assert SAMPLE*WIDTH*isqrt(LIMIT)*2**(3*SAMPLE*WIDTH//18) < FIELD
    # Only the 11^2 coordinate sees 1+R. Use an 11th root for its values.
    generator = np.unravel_index(coordinates[1+STEP], AXES)
    assert sum(generator) == generator[3] and generator[3] % 10 == 0
    phases = np.array([pow(ROOT, j*EXPONENT//COLUMN, FIELD)
                       for j in range(COLUMN)])[:, None]
    totals = np.zeros((2, DEGREE), dtype=np.int64)
    bases = np.zeros_like(totals)
    bases[:, 0] = 1
    words = []
    for start in starts:
        # Multiply by chi(A)^(-1) using local coordinates only.
        weighted = moments
        for axis, (matrix, log_a) in enumerate(zip(
                matrices, np.unravel_index(coordinates[start], AXES), strict=True)):
            shape = [1]*len(AXES)
            shape[axis] = AXES[axis]
            weighted = weighted * matrix[:, -log_a].reshape(shape) % FIELD
        # Collect all characters with the same value on (1+R/A)^(-1).
        inverse = pow(start, -1, COLUMN)
        indices = -np.arange(AXES[3])*(generator[3]//10)*inverse % COLUMN
        groups = np.zeros(COLUMN, dtype=np.int64)
        np.add.at(groups, indices, weighted.sum(axis=(0, 1, 2, 4)))
        for i, h in enumerate((1, 3)):
            geometric = four_terms(bases[i], phases, h)
            totals[i] += (groups % FIELD) @ geometric
            bases[i] = shift(bases[i], WIDTH*h)
    totals = totals % FIELD * pow(2*SIZE, -1, FIELD) % FIELD
    for vector in totals:
        words.append(sum(int(v % 2) << i for i, v in enumerate(vector)))
    return tuple(words)


def check_single_mark(moments, coordinates, matrices):
    """Use the same rank for a prime on one grid and a composite on the other."""
    tail = [53, 937, 2003, 4057, 6163, 9803, 10037]
    assert 8633+STEP == 23*41**2
    for start, expected_primes in ((4187, [34217]), (8633, [])):
        rows = [start, *tail]
        assert all(a % Q == 1 and gcd(a, WHEEL) == 1 and a % 5 in (2, 3) for a in rows)
        labels = [a+STEP*d for a in rows for d in range(1, WIDTH+1)]
        primes = [n for n in labels if all(n % j for j in range(2, isqrt(n)+1))]
        assert primes == expected_primes
        words = row_reads(rows, moments, coordinates, matrices)
        scalar = strip_read({5: list(enumerate(rows))}, levels(), STEP, WIDTH)
        conic, _, marks = conic_read(rows, (3, 5, 7, 11, 13), WIDTH)
        assert words == scalar == conic == (2, 8)
        assert marks == {1} and decode(*words) == (2,)
        print("Single marked label, words, proven primes", labels[0], words, primes)


def control():
    # The uniform-unit affine strip visits every shift once in this toy example.
    z, u = 573, 13
    assert gcd(u, WHEEL) == 1
    roots = {p: -(1+Q*z)*pow(Q*u, -1, p) % p for p in (2, 3, 5, 7, 11)}
    starts = []
    for t in range(WHEEL):
        start = 1+Q*((z+u*t) % WHEEL)
        allowed = all(t % p != residue for p, residue in roots.items())
        assert allowed == (gcd(start, WHEEL) == 1)
        if allowed:
            starts.append(start)
    assert len(starts) == 480 and len(set(starts)) == 480
    began = process_time()
    units, coordinates, matrices = setup()
    prepared = process_time()
    moments = character_moments(units, matrices)
    transformed = process_time()
    sample = starts[:SAMPLE]
    words = row_reads(sample, moments, coordinates, matrices)
    projected = process_time()

    # Independent controls. The full inverse is unnecessary for the preceding read.
    negative = np.ix_(*((-np.arange(s)) % s for s in AXES))
    counts = transform(moments, matrices)[negative]*pow(2*SIZE, -1, FIELD) % FIELD
    counts = counts.ravel()
    labels = [a+STEP*d for a in starts for d in range(1, WIDTH+1)]
    exact = [sum(n % j == 0 for j in range(1, isqrt(n-1)+1)) for n in labels]
    assert np.array_equal(counts[coordinates[labels]], exact)
    ranks = [j for j, value in enumerate(exact[:SAMPLE*WIDTH], 1) if value % 2]
    assert words == encode(ranks)
    # Check other combinations, including duplicate rows.
    for rows in (starts[-SAMPLE:], sample[::-1], sample[:1]*SAMPLE):
        positions = [starts.index(a)*WIDTH for a in rows]
        marks = [i*WIDTH+d+1 for i, offset in enumerate(positions)
                 for d in range(WIDTH) if exact[offset+d] % 2]
        assert row_reads(rows, moments, coordinates, matrices) == encode(marks)
    began_direct = process_time()
    prime = [bool(fmpz(n).is_prime()) for n in labels]
    direct = process_time()-began_direct
    assert all(not p or value % 2 for p, value in zip(prime, exact, strict=True))
    extras = sum(v % 2 for v in exact)-sum(prime)
    assert (SIZE, len(labels), sum(prime), extras) == (63_360, 1920, 888, 29)
    assert words == (7_094_803, 4_130_283)
    print("Group size, positions, primes and extra marks", SIZE, len(labels), sum(prime), extras)
    print("First 32 marks and two direct projected words", ranks, words)
    print("CPU ms: setup, common moments, one 32-address projection, all 1920 prime tests",
          [round(1000*v, 3) for v in (prepared-began, transformed-prepared,
                                      projected-transformed, direct)])
    check_single_mark(moments, coordinates, matrices)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for these checks")
    ctx.threads = 1
    ctx.prec = 160
    full_bounds()
    control()
