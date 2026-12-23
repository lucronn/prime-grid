"""Period filters and conjugate poles for the q^7 auxiliary row."""

from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_auxiliary import LABEL, LEVEL, root
from proth_diffusion_normalized import exponent_choice, section_bits
from proth_eta import EXPONENT


PERIOD = 7867
CONDUCTOR = 7 * PERIOD**2


def target():
    """Check the minimum period and its construction without forming M."""
    ratio = LABEL << (EXPONENT - 2 * LEVEL)
    bits = ratio.bit_length()
    last = isqrt(ratio // 7)
    assert bits == 32 and last == 23_580
    assert 7 * last * (2 * last + 1) < 2 * ratio
    assert 7 * (last + 1) * (2 * last + 1) > 2 * ratio
    assert (1 << bits) - ratio >= 1 and LEVEL > bits + 2
    reach = last // 3

    for period in range(1, PERIOD, 2):
        if period == 7865:
            # The second root forces a = 0 modulo this period.
            assert gcd(period, 21) == 1 and period // 2 <= reach
            k = 5 * 11 * 13
            assert k * k % period == 0 and k <= reach
        else:
            assert period // gcd(period, 21) <= reach

    assert fmpz(PERIOD).is_prime() and gcd(PERIOD, 21) == 1
    step = 3 * PERIOD
    modulus = 1 << (bits - 1)
    residue = (root(bits) * pow(step, -1, modulus)) % modulus
    a = step * min(residue, modulus - residue)
    c = 1 + 7 * a * a
    assert a == 10_071_766_848_099 and a.bit_length() < LEVEL - 2
    assert a % step == 0 and (c & -c) == 1 << bits
    assert c.bit_length() == 90 and c > 8 * CONDUCTOR

    half = pow(2, LEVEL - 1, PERIOD)
    phases = set()
    for k in range(-reach, reach + 1):
        ell = 3 * k
        phase = 7 * ell * (half * ell + a) % PERIOD
        assert phase == 63 * half * k * k % PERIOD
        assert (phase == 0) == (k == 0)
        if k:
            phases.add(phase)
    assert len(phases) == (PERIOD - 1) // 2
    assert phases.isdisjoint({-x % PERIOD for x in phases})
    assert phases.isdisjoint({2 * x % PERIOD for x in phases})
    assert 89 * 88 + 1 < PERIOD <= 90 * 89 + 1
    degree = 8 * PERIOD * (PERIOD + 1)
    assert degree < 2 * CONDUCTOR and gcd(PERIOD, 63) == 1
    assert PERIOD**2 > 1 << 25
    print("Rejected odd periods, noncentral phases tested, distinct phases",
          PERIOD // 2, 2 * reach, len(phases))
    print("a, a/L, c, bits in c", a, a // PERIOD, c, c.bit_length())
    print("Conductor, modular degree, field growth lower bound",
          CONDUCTOR, degree, PERIOD**2)
    print("Projected coefficient index bits", EXPONENT - LEVEL - 1 + LABEL.bit_length())


def shift_checks():
    """Check disjoint shifts and compare projection with a rescaled square row."""
    shifts_checked = 0
    projections = 0
    points = 0
    for j in range(6, 11):
        m = 1 << j
        seen = set()
        for a in range(3, m // 2, 6):
            for k in range(1, 26):
                for ell in (-3 * k, 3 * k):
                    shift = 7 * ell * (m // 2 * ell + a)
                    assert shift > 0 and shift not in seen
                    seen.add(shift)
        shifts_checked += len(seen)

        for p in (5, 11, 13, 17):
            for a in range(3 * p, m // 2, 6 * p):
                radius = 5 * p * m
                raw = set()
                for ell in range(-5 * p, 5 * p + 1):
                    if abs(a + m * ell) <= radius:
                        shift = 7 * ell * (m // 2 * ell + a)
                        if shift % p == 0:
                            raw.add(shift)
                scaled = set()
                for x in range(-radius // p, radius // p + 1):
                    if (x - a // p) % m == 0:
                        power = 7 * (p * p * x * x - a * a)
                        shift, remainder = divmod(power, 2 * m)
                        assert remainder == 0
                        scaled.add(shift)
                assert raw == scaled and len(raw) > 1
                points += len(raw)
                projections += 1
    print("Distinct shifts checked, rescaled rows, retained points",
          shifts_checked, projections, points)


def pole_checks():
    """Compare the largest-row pole with its involution on small exact sections."""
    rows = 0
    for j, u, witness in ((4, 1, 17), (6, 5, 89), (8, 1, 257), (10, 5, 1049)):
        m = 1 << j
        b = m // 2 - u
        assert (witness - b * b) % (2 * m) == 0
        bits = section_bits(witness)
        start = b * b % (2 * m)
        first = next(n for n in range(start, witness + 1, 2 * m)
                     if (bits[n // 8] >> (n % 8)) & 1)
        previous = 0
        for a in range(3, m // 2, 6):
            lead = min(b * a % m, -b * a % m)
            c = 1 + 7 * a * a
            order = first + 7 * lead * lead - c * b * b
            assert order < previous and order < -c * u * u
            previous = order
            rows += 1
    assert LEVEL % 2 == 0 and LEVEL >= 18
    k, residue = exponent_choice(LEVEL)
    assert residue % 17 != 0
    # b >= 7M/18, u < M/9, and M+u² < M²/4.
    assert 7 * 8 * 49 * 4 > 7 * 324
    assert 64 * (49 - 4) > 2 * 324
    assert 8 * (49 - 4) > 324
    print("Pole comparisons, Pell reduction index, y modulo 17", rows, k, residue)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    target()
    shift_checks()
    pole_checks()
    print("CPU seconds", round(process_time() - start, 4))
