"""Fold the first H_1375 probe to a level-nine form and check the Hecke bounds."""

from math import gcd, prod
from time import process_time

from flint import ctx, fmpz, nmod_poly

from grid_run_inverse import theta
from grid_run_theta import odd_pairs
from proth_eta import pentagonal


EXPONENT = 332_192_806
POWER = 1375
STEP = 1 + 3 * POWER
PRIMES = (7, 61, 88_807)
M = prod(PRIMES)
AUXILIARY = 569
NORM = STEP * AUXILIARY
MODULUS = 24 * NORM * M


def first_term():
    """Remove three exact Hecke factors and locate the first nonzero term."""
    assert (5 * (1 << 22) - 2) // 3 - POWER == 6_989_131
    assert (1 + 5 * pow(2, EXPONENT + 22, 9)) % 9 == 3
    for p in PRIMES:
        assert fmpz(p).is_prime() and p % 3 == 1
        assert (1 + 5 * pow(2, EXPONENT + 22, p*p)) % (p*p) in range(p, p*p, p)
    assert STEP * pow(2, EXPONENT, 9) % 9 == 1
    first = 65 + 72 * ((-STEP * pow(2, EXPONENT, M) - 65) * pow(72, -1, M) % M)
    assert first == 277_873_121 and fmpz(first).is_prime()
    print("Extracted factors and first two-square input", M, first)


def sample_witnesses():
    """Construct small members of one narrow band, at the actual exponent."""
    assert fmpz(AUXILIARY).is_prime() and AUXILIARY % 72 == 65
    root_m = 0
    for p in PRIMES:
        root = next(i for i in range(p) if (i*i + NORM) % p == 0)
        root_m += root * (M // p) * pow(M // p, -1, p)
    assert (root_m**2 + NORM) % M == 0
    samples = []
    for i in range(100_000_001, 100_000_017):
        b, c = 1 + MODULUS * i, MODULUS
        r = b*b + NORM * c*c
        assert gcd(b, c) == gcd(r, MODULUS) == 1
        root_r = b * pow(c, -1, r) % r
        root = root_m + M * ((root_r - root_m) * pow(M, -1, r) % r)
        modulus = M * r
        residue = root * pow(2, EXPONENT // 2, modulus) * pow(AUXILIARY, -1, modulus)
        base = 18 * AUXILIARY
        a = 1 + base * ((residue - 1) * pow(base, -1, modulus) % modulus)
        t = AUXILIARY * a*a
        assert t % 72 == 65 and (t + STEP * pow(2, EXPONENT, modulus)) % modulus == 0
        assert t < (1 << 87) * r*r and a % AUXILIARY == 1
        samples.append(r)
    assert len(set(samples)) == len(samples)
    assert ((max(samples) - min(samples)) << 20) < min(samples)
    print("CRT witnesses in one band", len(samples))


def count_bound():
    """Verify the coarse integer inequalities in the second-moment calculation."""
    z_bits = 55_365_442
    r_bits = 110_730_906
    count_bits = 55_365_390
    assert NORM + 1 < 1 << (r_bits - 2 * z_bits)
    assert MODULUS < 1 << (z_bits - count_bits - 1)
    assert AUXILIARY * (18 * AUXILIARY * M)**2 < 1 << 87
    assert 87 + 3 * r_bits < EXPONENT
    assert 87 + 2 * r_bits < EXPONENT - 20
    assert (STEP * (1 << 20) + 1) * ((1 << 20) + 1) < (STEP + 1) << 40
    assert r_bits + 1 < 1 << 27
    assert r_bits * (1 << 20) < 1 << 47
    bound = 4 * count_bits - 6 - r_bits - 3 * 27 - 47
    assert bound == 110_730_520
    print("Strict exponent lower bound for the Hecke dimension", bound)


def folded(offset, size):
    """F without its leading monomial, from the polynomial in W."""
    w = theta(size + 1)
    unit = w.right_shift(1)
    delta = (w + w.pow_trunc(4, size + 1)).right_shift(1).pow_trunc(3, size)
    phi = unit.mul_low(1 + w + w.pow_trunc(2, size), size)
    value = delta.mul_low(unit.pow_trunc(POWER * offset, size), size)
    return value.mul_low(phi.pow_trunc((offset + 8) // 3, size), size)


def small_forms():
    for m, shift in ((5, 10), (7, 10), (9, 10), (5, 12), (7, 12)):
        offset = 1 << (m - 1)
        n = (5 * (1 << shift) - 2) // 3 - POWER
        target = (1 + 5 * (offset << shift)) // 3
        start = (STEP * offset + 17) // 3
        form = folded(offset, target - start + 1)
        ratio = nmod_poly([int(x) for x in theta(3 * n + 1).right_shift(1).coeffs()[::3]], 2)
        gate = ratio.mul_low(theta(n + 1).right_shift(1).pow_trunc(POWER, n + 1), n + 1)
        bit = sum(odd_pairs(1 + offset * (3 * u + 1)) for u in range(n + 1) if gate[n - u]) % 2
        assert bit == int(form[target - start])
        print("m, label, bit", m, n, bit)


def log_derivative():
    size = 4096
    e1 = nmod_poly(pentagonal(1, size), 2)
    e3 = nmod_poly(pentagonal(3, size), 2)
    unit = e3.pow_trunc(6, size).mul_low(e1.inverse_series_trunc(size), size)
    source = folded(16 * size, 8 * size)
    assert all(source[8 * i] == unit[i] for i in range(size))
    sigma = unit.derivative().left_shift(1).mul_low(unit.inverse_series_trunc(size), size)
    w = theta(size)
    delta = (w + w.pow_trunc(4, size)).mul_low((1 + w).pow_trunc(8, size), size)
    assert sigma + sigma.pow_trunc(2, size) == delta
    print("Eta and logarithmic derivative coefficients", size)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    first_term()
    sample_witnesses()
    count_bound()
    small_forms()
    log_derivative()
    print("CPU seconds", round(process_time() - start, 3))
