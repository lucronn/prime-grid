"""Residue projections and finite-window bounds for the inverse-theta scan."""

from math import isqrt
from time import process_time

from flint import ctx, fmpz, nmod_poly

from grid_run_inverse import inverse_ratio, theta
from grid_run_locator import BLOCK, EXPONENT, OFFSETS, SCAN
from grid_strip_holdout import small_primes
from proth_cm58wraplogarchive import prime_index


def scaled(m, length, offsets, depth):
    """Compare direct reversion with the projected Laurent series in each lane."""
    b = 1 << m
    stride = 8 * length
    period = b * stride
    assert len(set(offsets)) == 4 and max(offsets) < length
    prec = 3 * depth * period
    w = theta(prec)
    inverse = inverse_ratio(prec)
    p = w.pow_trunc(17, prec) + w.pow_trunc(20, prec)
    base = w.right_shift(1).inverse_series_trunc(prec)
    variable = nmod_poly([0, 1], 2)
    v = inverse.inverse_series_trunc(3 * depth).left_shift(1)
    v3 = v.pow_trunc(3, 3 * depth)
    scan = nmod_poly([], 2)
    projected = nmod_poly([], 2)
    exponents = set()
    for i, u in enumerate(offsets):
        c = 3 * (2 * i + 1) * length - 1 - 3 * u
        exponents.add(3 * i * stride - 4 * c)
        scaled_c = b * c
        assert scaled_c < 3 * period - b
        # Shift the Laurent series up by B*C so all indices are nonnegative.
        shifted = p.mul_low(base.pow_trunc(scaled_c, prec), prec)
        assert all((j-scaled_c) % 24 == 1 for j, bit in enumerate(shifted) if bit)
        lane = nmod_poly([], 2)
        for h in reversed(range(depth)):
            index = scaled_c + 3 * period * h
            lane = lane.mul_low(v3, 3 * depth) + int(shifted[index + 1])
            scan[3 * (4 * h + i)] = inverse[index - 16]
        expected = nmod_poly([], 2)
        for h in range(depth):
            expected[3*h] = scan[3 * (4 * h + i)]
        assert lane == expected.mul_low(1 + variable**3, 3 * depth)
        projected += lane.pow_trunc(4, 12 * depth).left_shift(3*i)
    assert len(exponents) == 4
    assert projected.truncate(12*depth) == scan.mul_low(1 + variable**12, 12*depth)
    print("Scaled exponent, block size, scan bits, ones", m, length, 4*depth,
          sum(int(bit) for bit in scan))


def witness_primes():
    """Increasing primes 3 modulo 4, in bounded segments."""
    trial = list(small_primes(8192))[1:]
    for low in range(1 << 21, 1 << 26, 1 << 20):
        block = prime_index(low, low + (1 << 20), trial)
        yield from block[block % 4 == 3].tolist()


def progressions():
    """Certify independent finite truncations without constructing the huge shifts."""
    for phase, flag in enumerate(SCAN):
        assert flag == (0 if phase % 2 else 1 << (phase//2 % 4))
    assert len(set(OFFSETS[:4])) == 4
    expected = (163_153_994, 156_681_039, 149_724_333, 143_165_082)
    last = used = 0
    primes = witness_primes()
    for i, u in enumerate(OFFSETS[:4]):
        j = (2 * i + 1) * BLOCK - 1 - u
        c = 3 * j + 2
        assert last < j < 1 << 21 and c < 3 * 8 * BLOCK - 1
        for ell in range(last + 1, j + 1):
            while True:
                p = next(primes)
                used += 1
                if pow(102 * ell, (p-1)//2, p) == 1:
                    break
        d = (int(68 * (c+1)).bit_length() + 1) // 2
        assert 68 * (c+1) < 4**d
        lower = EXPONENT//2 - d - 7 - 2 * p.bit_length() * j
        assert lower == expected[i]
        print("Lane, first j, C, largest prime, primes visited, log bound",
              i, j, c, p, used, lower)
        last = j


def small_witness():
    """Construct one complete progression member and test all competing labels."""
    b = 1 << 1601
    j = 12
    c = 3*j + 2
    value, modulus = 1, 102
    primes = witness_primes()
    chosen = []
    for ell in range(1, j+1):
        p = next(p for p in primes if pow(102*ell, (p-1)//2, p) == 1)
        chosen.append(p)
        root = int(fmpz(3*b*ell*pow(17, -1, p)).sqrtmod(p))
        if (17*root*root - 3*b*ell) % (p*p) == 0:
            root += p
        value += modulus * ((root - value) * pow(modulus, -1, p*p) % (p*p))
        modulus *= p*p
    start = isqrt(b*c//17) + 1
    x = start + (value-start) % modulus
    r = 17*x*x - b*c
    assert 1 <= r < b and r % 24 == 1 and x % 102 == 1
    for ell, p in enumerate(chosen, 1):
        other = b*(c-3*ell) + r
        assert other % p == 0 and other % (p*p) != 0
    print("Example exponent, residue bits, competitors", 1601, r.bit_length(), j)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    scaled(3, 4, (3, 1, 0, 2), 8)
    scaled(5, 8, (2, 6, 4, 5), 4)
    small_witness()
    progressions()
    print("CPU seconds", round(process_time()-start, 3))
