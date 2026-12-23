"""Shared square-gcd and unit streams for the first doubled-grid read."""
from itertools import combinations
from math import isqrt, prod
from time import process_time

from flint import ctx, fmpz, fmpz_poly, nmod_poly
import numpy as np

from grid_joint_diagonals import UPPER, first_labels
from grid_read_tensor import rank
from proth_eta import EXPONENT
from proth_eta_window import rational_degree
from proth_unit import interval


def flags(n, length, raw):
    """The term at t tests gcd(n,6t+1), for small control moduli only."""
    g = np.gcd(n, 6*np.arange(length)+1)
    if raw:
        return np.square(np.sqrt(g).astype(np.int64)) == g
    return g == 1


def controls():
    differences = prime_powers = 0
    for n in range(17, 10_000, 24):
        count = (n+1)//6
        raw = int(flags(n, count, True).sum()) % 2
        unit = int(flags(n, count, False).sum()) % 2
        pairs = sum(n % d == 0 for d in range(1, isqrt(n)+1))
        factors = fmpz(n).factor()
        assert raw == pairs % 2
        assert unit == interval(n) % 2 == (len(factors) == 1)
        squares = [d for d in range(1, isqrt(n)+1) if n % (d*d) == 0]
        assert raw == sum(interval(n//(d*d)) for d in squares) % 2
        differences += unit != raw
        prime_powers += unit
    print("Single inputs, unit ones, raw/unit differences", len(range(17, 10_000, 24)),
          prime_powers, differences)


def expected_polynomial(numbers, raw):
    """Combine coincident orders by symmetric difference over the binary field."""
    orders = set()
    for n in numbers:
        if raw:
            local = {n//(d*d) for d in range(1, isqrt(n)+1) if n % (d*d) == 0}
        else:
            local = {prod(int(p) for p, _ in fmpz(n).factor())}
        orders ^= local
    poly = nmod_poly([1], 2)
    for d in sorted(orders):
        poly *= nmod_poly(list(map(int, fmpz_poly.cyclotomic(d))), 2)
    return sum(int(c) << i for i, c in enumerate(poly))


def shared(numbers, power, raw):
    """Compare the actual synchronized XOR, minimal polynomial and finite cut."""
    length = pow(6, -1, prod(numbers))
    assert all(n % (3*power) == power+1 for n in numbers)
    assert 0 < length < 500_000
    stream = np.zeros(length, bool)
    target = 0
    for n in numbers:
        local = flags(n, n, raw)
        assert int(local.sum()) % 2 == 0
        stream ^= np.resize(local, length)
        if raw:
            target ^= sum(n % d == 0 for d in range(1, isqrt(n)+1)) % 2
        else:
            target ^= interval(n) % 2
    assert int(stream.sum()) % 2 == target

    polynomial = expected_polynomial(numbers, raw)
    degree = polynomial.bit_length()-1
    samples = 2*degree+2
    assert length >= samples
    bits = int.from_bytes(np.packbits(stream[:samples], bitorder="little"), "little")
    observed, _, denominator = rational_degree(bits << 1, samples)
    assert (observed, denominator) == (degree, polynomial)
    width = power//2
    assert length >= width*degree
    table = stream[:width*degree].reshape(degree, width)
    assert rank(table) == min(degree, width)
    return degree


def joint_controls():
    total = full_rank = maximum = 0
    for power, labels in ((16, (0, 1, 2, 3, 6, 17)), (64, (0, 1, 2)), (256, (0, 1))):
        for pair in combinations(labels, 2):
            numbers = tuple(1+power*(3*u+1) for u in pair)
            for raw in (False, True):
                degree = shared(numbers, power, raw)
                total += 1
                full_rank += degree >= power//2
                maximum = max(maximum, degree)
    for raw in (False, True):
        degree = shared((17, 65, 113), 16, raw)
        total += 1
        full_rank += degree >= 8
    print("Joint checks, full cuts, maximum degree", total, full_rank, maximum)


def natural_controls():
    """Check the first rough contribution before the first local interval ends."""
    tested = maximum = 0
    for power in (256, 1024):
        rows = []
        for u in range(17):
            n = 1+power*(3*u+1)
            factors = fmpz(n).factor()
            smooth = prod(int(p)**e for p, e in factors if p <= 17)
            root = isqrt(smooth)
            if root*root != smooth:
                continue
            rough = min(int(p) for p, _ in factors if p > 17)
            count = (n+1)//6
            baseline = flags(smooth, count, True)
            assert int(baseline.sum()) % 2 == (root % 12 in (1, 11))
            residual = flags(n, count, True) ^ baseline
            rows.append((n, rough, residual))

        for size in range(1, len(rows)+1):
            for group in combinations(rows, size):
                first = group[0][0]
                rough = min(q for _, q, _ in group)
                if 17*rough >= first:
                    continue
                length = (17*rough-1)//6+1
                stream = np.zeros(length, bool)
                for _, _, row in group:
                    stream ^= row[:length]
                event = int(np.flatnonzero(stream)[0])
                assert 17 < 6*event+1 <= 17*rough
                assert sum(int(row[event]) for _, _, row in group) == 1
                bits = int.from_bytes(np.packbits(stream, bitorder="little"), "little")
                degree, _, _ = rational_degree(bits << 1, length)
                assert degree > event
                maximum = max(maximum, event)
                tested += 1
    print("Natural groups, longest initial zero run", tested, maximum)


def actual():
    """Use the cached 34-bit exclusions and modular powers for the true labels."""
    labels, trial = first_labels()
    ordinary = labels[trial[labels]]
    multipliers = 3*labels+1
    m = EXPONENT-1
    weights = int((3*ordinary+1).sum())
    assert len(ordinary) == 232_138 and weights == 2_433_187_278_004
    assert labels[0] == 2 and int(labels[-1]) < UPPER
    assert pow(2, m, 24) == 16 and int(multipliers[-1]) < 1 << 25
    max_factors = (m+25)//34
    lower = weights*(UPPER-max_factors)//UPPER
    assert lower > 1 and len(ordinary)*UPPER**2 > 1 << 85
    print("Strict raw order lower bound in units of B", lower)
    print("Unit order floor", len(ordinary)*UPPER**2)

    u = 19_433
    square = 751**2
    assert u in labels and (1+(3*u+1)*pow(2, m, square)) % square == 0
    # At each label at least one of these multipliers is coprime to N.
    blocked = np.ones(len(labels), bool)
    for c in (5, 11, 17):
        blocked &= (1+multipliers*pow(2, m, c)) % c == 0
        if not blocked.any():
            break
    assert not blocked.any() and c == 17 < UPPER
    assert c*(3*u+1) < square*int(multipliers[0]) and c < square
    print("Largest multiplier needed, guaranteed initial zeros", c, (UPPER-1)//6+1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    controls()
    joint_controls()
    natural_controls()
    actual()
    print("CPU seconds excluding subprocesses", round(process_time()-start, 4))
