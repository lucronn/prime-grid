"""Read the exact contribution of a dyadic direction across a quadratic panel."""

from math import prod
from time import process_time

import gmpy2 as gp
import numpy as np

from grid_sphere_jacobi import (
    HIGH,
    L_BITS,
    WIDTH,
    S,
    Y,
    coefficient,
    decode,
    label,
    panel,
)
from grid_sphere_plain import digest
from grid_sphere_window import primes
from proth_diffusion_pascalrank import packed

DEPTH = 83_048_219
ADDRESS = 5_467_891
SEED = 20261230
CHUNK = 1 << 17


def floors(a, c, bits, squares):
    """Bracket floor((a+c*t²)/2^bits) by carrying five 16-bit digits."""
    shift = max(0, bits - 80)
    if bits < 80:
        a = gp.mpz(a) << (80 - bits)
        c = gp.mpz(c) << (80 - bits)
    lower = np.zeros_like(squares)
    # The omitted numerator is strictly below t²+1, so its floor is at most t².
    upper = squares if shift else lower.copy()
    for _ in range(5):
        x, y = int((a >> shift) & 65535), int((c >> shift) & 65535)
        term = x + y * squares
        lower = (lower + term) >> 16
        upper = (upper + term) >> 16
        shift += 16
    return lower, upper


def filters(top, step, a, c, q):
    """Local square membership tables. Share all long reductions across primes."""
    moduli = [int(p) for p in primes(401) if p > 5]
    base = prod(moduli)
    z, h, left, right, stride = (int(value % base) for value in (top, step, a, c, q))
    tables = []
    for p in moduli:
        valid = np.zeros(p, dtype=bool)
        residues = np.arange(p, dtype=np.int64)
        valid[residues**2 % p] = True
        if h % p == 0:
            valid = valid[(25 * (z % p) - residues**2) % p]
        tables.append((p, left % p, right % p, stride % p, z % p, h % p, valid))
    return tables


def point(top, step, width, g, index, projection):
    """Check integrality, signs and the exact norm for both possible second roots."""
    n = label(top, step, width, index)
    diff = 25 * n - projection**2
    if diff < 0:
        return []
    root, rem = gp.isqrt_rem(diff)
    if rem:
        return []
    del diff
    assert gp.f_mod_2exp(root, g) == 0
    hits = []
    for t in {root, -root}:
        x, rx = divmod(-3 * projection - 4 * t, 25)
        y, ry = divmod(4 * projection - 3 * t, 25)
        if not (rx or ry) and y > 0 and x % 4 == 1 and y % 4 == 0:
            assert x * x + y * y == n
            hits.append((index, x, y))
    return hits


def scan(top, step, width, g, verbose=False):
    """Require all norms 1 mod 2^(g+1), |V| < 2^(2g-1), and (3*width/2)^2 < 2^47."""
    bits = 2 * g - 1
    q = gp.mpz(1) << bits
    if (
        width <= 0
        or width % 2
        or (3 * width // 2) ** 2 >= 1 << 47
        or step <= 0
        or (25 * top).bit_length() > 2 * bits
        or gp.f_mod_2exp((top - 1) | step, g + 1)
    ):
        raise ValueError("Outside the admissible projection or carry range")
    a = gp.f_mod_2exp(5 + 5 * ((top - 1) >> 1), bits)
    c = gp.f_mod_2exp(-5 * (step >> 1), bits)
    tables = filters(top, step, a, c, q)
    hits = []
    counts = np.zeros(len(tables) + 1, dtype=np.int64)
    ambiguous = 0
    for first in range(0, width, CHUNK):
        entries = np.arange(first, min(first + CHUNK, width), dtype=np.int64)
        squares = (3 * (entries - width // 2) + 1) ** 2
        low, high = floors(a, c, bits, squares)
        extra = high > low
        ambiguous += int(extra.sum())
        indices = np.concatenate((entries, entries, entries[extra]))
        offsets = np.concatenate((low, low + 1, high[extra] + 1))
        inputs = np.concatenate((squares, squares, squares[extra]))
        counts[0] += len(inputs)
        for row, (p, left, right, stride, z, h, valid) in enumerate(tables, 1):
            v = (left + right * inputs - stride * offsets) % p
            keep = (
                valid[v] if not h else valid[(25 * (z - h * (inputs % p)) - v * v) % p]
            )
            indices, inputs, offsets = indices[keep], inputs[keep], offsets[keep]
            counts[row] += len(inputs)
            if len(inputs) == 0:
                break
        for index, t2, m in zip(indices, inputs, offsets, strict=True):
            projection = a + c * int(t2) - q * int(m)
            hits.extend(point(top, step, width, g, int(index), projection))
    if verbose:
        print(
            "Extra quotients, candidates after 0, 4, 8, 16, 24, all tests",
            ambiguous,
            counts[[0, 4, 8, 16, 24, -1]].tolist(),
        )
    return sorted(hits)


def planted(wheel, length, v):
    """Generate a second legal origin with one known nonzero contribution."""
    f = wheel << S
    mid = length // 2
    top, step = panel(f, length, mid, v, WIDTH)
    n = label(top, step, WIDTH, ADDRESS)
    del top, step
    shift = n.bit_length() // 2 - 100
    center = gp.isqrt(n >> (2 * shift + 1)) << shift
    # Absorb every wheel prime except five in the two strides.
    # x=1 and y=125 mod 375 give N=1 mod 5 and N=2 mod 3.
    reduced = wheel // 5

    def below(target, exponent, initial, residue, odd):
        stride = reduced << exponent
        k = (target - initial) // stride
        wanted = (residue - initial) * pow(int(stride % 375), -1, 375)
        k -= (k - wanted) % 375
        if odd and k % 2 == 0:
            k -= 375
        return initial + stride * k

    first = below(7 * center, S - 1, 5, -3 + 4 * 125, False)
    second = below(center, DEPTH, 0, -4 - 3 * 125, True)
    del center
    x, rx = divmod(-3 * first - 4 * second, 25)
    y, ry = divmod(4 * first - 3 * second, 25)
    assert not (rx or ry) and x % 4 == 1 and y % 4 == 0 and y > 0
    assert gp.bit_scan1(-4 * x - 3 * y) == DEPTH
    delta, rem = divmod(x * x + y * y - n, 3 * f)
    assert not rem and 0 <= mid + delta < length
    return mid + delta, (ADDRESS, x, y)


def full():
    start = process_time()
    wheel = gp.primorial(Y) // 6
    assert wheel.bit_length() == 48_402_918 and wheel % 3 == 1
    length = gp.mpz(1) << L_BITS
    f = wheel << S
    assert 332_192_817 == (f * length).bit_length()
    state = gp.random_state(SEED)
    u, v = gp.mpz_random(state, length), gp.mpz_random(state, length)
    for known in (False, True):
        expected = []
        if known:
            u, pair = planted(wheel, length, v)
            expected = [pair]
        top, step = panel(f, length, u, v, WIDTH)
        assert top.bit_length() <= HIGH
        assert label(top, step, WIDTH, 0).bit_length() > 332_192_839
        assert top % 24 == 17 and step % 24 == 0
        print("Constructed, bits, K digest", known, top.bit_length(), digest(top))
        read = process_time()
        result = scan(top, step, WIDTH, DEPTH, verbose=True)
        elapsed = process_time() - read
        assert result == expected
        answer = coefficient(i for i, _, _ in result)
        assert decode(answer, WIDTH) == tuple(i for i, _, _ in expected)
        print(
            "Exact points, packed contribution, scan CPU",
            len(result),
            packed(answer.to_list()),
            elapsed,
        )
        for i, x, y in result:
            print("Address, digest |x|, y", i, digest(abs(x)), digest(y))
        del top, step
    print("Total CPU", process_time() - start)


if __name__ == "__main__":
    full()
