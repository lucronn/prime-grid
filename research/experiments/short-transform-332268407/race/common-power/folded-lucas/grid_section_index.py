"""Power-index rewrites for the first H_1375 gate, with exact recurrence sizes."""

from math import isqrt, prod
from time import process_time

from flint import ctx, fmpz, fmpz_mat, nmod_poly

from grid_joint_diagonals import first_labels
from grid_joint_form import EXPONENT, POWER, STEP, folded
from grid_run_inverse import theta
from grid_run_theta import odd_pairs
from proth_eta_window import rational_degree


def survivor_gates(distances, original):
    """Branch on just one new effective power bit, then screen with the known live labels."""
    size = 576
    unit = theta(size + 1).right_shift(1)
    ratio = nmod_poly([int(x) for x in theta(3*size + 1).right_shift(1).coeffs()[::3]], 2)
    prefix = ratio.mul_low(unit.pow_trunc(POWER, size), size)
    # Low-first packed series. Changes at step d multiply by S(z^(d/3)).
    original_bits = sum(int(v) << i for i, v in enumerate(prefix.coeffs()))
    mask = (1 << size) - 1
    steps = sorted([3 << i for i in range(22)] + [9 << i for i in range(20)])
    assert max(3 << 21, 9 << 19) <= original < min(3 << 22, 9 << 20)
    states = [original_bits]
    counts = []
    later = []
    for step, stop in zip(steps, steps[1:] + [original + 1]):
        candidates = distances[(distances >= step) & (distances < min(stop, step + size))]
        if step >= size:
            assert states == [original_bits] and stop <= 2 * step
            witness = next(int(d) - step for d in candidates if original_bits >> (int(d)-step) & 1)
            later.append(witness)
            continue
        assert stop <= size
        required = sum(1 << int(d) for d in candidates)
        shifts = [(i*i-1) * (step // 3) for i in range(2, isqrt(size)+1)
                  if i % 3 and (i*i-1) * (step // 3) < size]
        extensions = []
        for state in states:
            shifted = state
            for amount in shifts:
                shifted ^= state << amount
            for bits in (state, shifted & mask):
                if bits & required == required:
                    extensions.append(bits)
        states = extensions
        counts.append(len(states))
    assert states == [original_bits] and len(counts) == 14 and len(later) == 28
    print("Surviving low choices", counts)
    print("Higher-bit witness distances beyond the first change", later)


def endpoints():
    labels, trial = first_labels()
    maximum = int(labels[-1])
    original = (5 * (1 << 22) - 2) // 3 - POWER
    assert (original, maximum) == (6_989_131, 6_989_113) and trial[maximum]
    for u in (original, maximum):
        k = 3 * u + 1
        assert (1 + pow(2, EXPONENT, 72) * k) % 72 == 65
        assert not odd_pairs(65) and odd_pairs(137)
        # 72 M = k B - 136 and B > 136.
        assert 72 * (1 << 18) < k - 1 < k < 72 * (1 << 19)
        assert 16 * k < 9 * 72 * (1 << 19)
    assert EXPONENT + 19 == 332_192_825
    survivor_gates(original - labels[::-1], original)
    print("Endpoint labels and log2 period", original, maximum, EXPONENT + 19)


def smooth_cutoff():
    """Certify the exponent bound by an exact inverse of an integer basis."""
    primes = [p for p in range(3, 98, 2) if fmpz(p).is_prime()]
    precision = 2048
    modulus = 1 << precision
    size = len(primes)
    rows = [[int(i == j) for i in range(size)] for j in range(size)]
    products = primes.copy()
    for digit in range(1, precision):
        flagged = [i for i, v in enumerate(products) if v & (1 << digit)]
        pivot = flagged[0]
        for i in flagged[1:]:
            products[i] = products[i] * products[pivot] % modulus
            rows[i] = [x + y for x, y in zip(rows[i], rows[pivot])]
        products[pivot] = products[pivot]**2 % modulus
        rows[pivot] = [2 * y for y in rows[pivot]]
    assert all(v == 1 for v in products)
    reduced = fmpz_mat(rows).lll()
    assert abs(reduced.det()) == modulus // 2
    for row in reduced.tolist():
        assert prod(pow(p, int(v), modulus) for p, v in zip(primes, row)) % modulus == 1
    numerator, denominator = reduced.inv().numer_denom()
    maximum = max(abs(x) for x in numerator.entries())
    assert denominator > maximum * (1 << 84)
    print("Primes, precision, certified exponent-sum threshold", size, precision, 84)


def scaled_gate(exponent):
    """Extract the relevant mod-24 class of the folded form at a shorter gate."""
    offset = 1 << exponent
    index = (1 + 5 * (offset << 10)) // 3
    start = (STEP * offset + 17) // 3
    width = index - start
    form = folded(offset, width + 1)
    coeffs = [int(form[i]) for i in range(width % 24, width + 1, 24)]
    series = nmod_poly(coeffs[coeffs.index(1):], 2)
    degree = len(coeffs) - coeffs.index(1) - 1
    return index, series, degree


def power_sequences():
    for exponent in (4, 6):
        index, series, degree = scaled_gate(exponent)
        period = 1 << degree.bit_length()
        w = theta(3 * degree + 1)
        ratio = nmod_poly([int(x) for x in w.right_shift(1).coeffs()[::3]], 2)
        values = []
        for _ in range(period):
            values.append(int(series[degree]))
            series = series.mul_low(ratio, degree + 1)
        for p in (3, 11, 19):
            offsets = [(pow(p, 2*j+1, 8*period) - index) // 8 % period
                       for j in range(2*period)]
            assert len(set(offsets[:period])) == period
            word = 1 + sum(values[s] << (j+1) for j, s in enumerate(offsets))
            complexity = rational_degree(word, 2*period)[0]
            assert complexity == degree + 1
            if p == 3:
                assert offsets.index(0) == period - 1
            print("Scaled exponent, base, degree, recurrence, period, match",
                  exponent, p, degree, complexity, period, offsets.index(0))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    power_sequences()
    smooth_cutoff()
    endpoints()
    print("CPU seconds", round(process_time() - start, 3))
