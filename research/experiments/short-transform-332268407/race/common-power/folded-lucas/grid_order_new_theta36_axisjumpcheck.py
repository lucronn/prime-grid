"""Deterministic full-size negative control for the truncated LCM products."""
from math import isqrt
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_affine_depth import N, W
from grid_order_new_theta36_axisjump import BLOCK, MODULUS, R, Y, decode
from grid_radial_walk import saved_step
from grid_reciprocal_density import tree_product
from grid_strip_holdout import small_primes


WIDTHS = (64, 40)
ROWS = 65_536
PER_COLUMN = 2429


def columns():
    # Use disjoint sets of verified primes strictly above the screen.
    count = PER_COLUMN*max(WIDTHS)
    interval = 4_000_000
    keep = np.ones(interval, dtype=bool)
    for p in small_primes(isqrt(Y+interval)):
        keep[(-Y-1) % p::p] = False
    primes = (Y+1+np.flatnonzero(keep))[:count]
    assert len(primes) == count and np.all(np.diff(primes) > 0)
    assert 1 << 27 < primes[0] < primes[-1] < 1 << 28
    assert all(fmpz(int(p)).is_prime() for p in primes)
    assert 27*(PER_COLUMN-1) > 65_536
    print("Prime count, first, last", count, primes[0], primes[-1])
    return [tree_product(block) for block in primes.reshape(max(WIDTHS), PER_COLUMN)]


def column_residue(moduli):
    """Combine the equations z = j mod P_j with a balanced product tree."""
    pairs = [(fmpz(j), p) for j, p in enumerate(moduli)]
    while len(pairs) > 1:
        merged = []
        for (a, m), (b, n) in zip(pairs[::2], pairs[1::2], strict=True):
            t = (b-a)*pow(m % n, -1, n) % n
            merged.append((a+t*m, m*n))
        pairs = merged
    z, modulus = pairs[0]
    assert all(z % p == j for j, p in enumerate(moduli))
    return z, modulus


def raw_products(origin, stride):
    # Each aligned block is a translate by a multiple of 8*4096.
    block = 1
    for j in range(BLOCK):
        block = block*(origin+stride*j) % MODULUS
    assert block % (8*BLOCK) == 1
    answers = []
    for width in WIDTHS:
        length = ROWS*width
        answer = pow(block, length//BLOCK, MODULUS)
        # Independent low-word multiplication over all slots.
        direct = 1
        for first in range(0, length, 1 << 16):
            indices = np.arange(first, first+(1 << 16), dtype=np.uint64)
            direct = direct*int(np.prod(origin+stride*indices, dtype=np.uint64)) % MODULUS
        assert answer == direct
        answers.append(answer)
    return answers


def control():
    started = process_time()
    moduli = columns()
    z, modulus = column_residue(moduli)
    q = saved_step()
    wheel = fmpz.primorial_ui(Y)//W
    scale = 2*W*q*wheel
    origin = int((1+2*W*q) % MODULUS)
    stride = int(2*scale % MODULUS)
    print("Bits of q, L, prime product, scale", q.bit_length(), wheel.bit_length(),
          modulus.bit_length(), scale.bit_length())
    # n = 1 + scale*(1 + 2*(t+j)). Pick t so P_j divides n at column j.
    inv = pow(scale % modulus, -1, modulus)
    target = (-(1+inv)*((modulus+1)//2)-z) % modulus
    assert (1+(scale % modulus)*(1+2*(target+z))) % modulus == 0
    # Choose a lift near n=3X/2. Use just the leading 96 bits of the scale.
    shift = scale.bit_length()-96
    center = (fmpz(3) << (N-2-shift))//(scale >> shift)
    base = center+(target-center) % modulus
    first = 1+scale*(1+2*base)
    delta = 2*scale*(2*R*modulus+max(WIDTHS))
    assert first >> (N-2) >= 5 and (first+delta) >> (N-2) <= 6
    assert 3*(q.bit_length()-1) > N+1
    # Each row uses t=base+modulus*h. Choose h to put A in its address class.
    ring = 2*R
    half = int((wheel-1)//2 % ring)
    bias = (int(base % ring)+half*pow(int(wheel % ring), -1, ring)) % ring
    multiplier = pow(int(modulus % ring), -1, ring)
    rows = []
    for g, width in enumerate(WIDTHS):
        address = g*R+width*np.arange(ROWS, dtype=np.int64)
        h = (address-bias)*multiplier % ring
        assert np.array_equal((bias+h*int(modulus % ring)) % ring, address)
        rows.append(h)
    assert len(np.unique(np.concatenate(rows))) == 2*ROWS

    raw = raw_products(origin, stride)
    truncated = decode(raw, origin, stride, R, WIDTHS, ROWS, True)
    exact = decode([1, 1], origin, stride, R, WIDTHS, ROWS, True)
    assert raw == [1, 25_165_825] and truncated == (1, 2_406_813) and exact is None
    group, slot = truncated
    row, column = divmod(slot, WIDTHS[group])
    h = int(rows[group][row])
    nominee = 1+scale*(1+2*(base+modulus*h+column))
    assert first <= nominee < first+delta
    assert nominee % moduli[column] == 0 and nominee % wheel == 1
    assert nominee % MODULUS == (origin+stride*slot) % MODULUS
    print("Raw products, proposal, exact proposal", raw, truncated, exact)
    print("Row, column, h, label bits, divisor bits, CPU seconds", row, column,
          h, nominee.bit_length(), moduli[column].bit_length(), process_time()-started)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    control()
