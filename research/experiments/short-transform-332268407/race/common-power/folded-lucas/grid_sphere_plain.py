"""A rectangular family with a common Lucas seed and ordinary residue queries."""

from hashlib import sha256
from time import process_time

import gmpy2 as gp
import numpy as np
from flint import arb, ctx

from grid_sphere_hurwitzcut import prime_count
from proth_diffusion_filter import PROOF, SETUP, YEAR

S = 69_863_460
Y = 1 << 25
R = 1 << 22
COUNT = 2 * R
WHEEL_BITS = 48_402_918
DRAW = 20261220


def parameters(s, cutoff, r):
    """The sample space uses a full number of complete periods at both levels."""
    if s <= 0 or s % 2 or cutoff < 7 or r < 2:
        raise ValueError("Need positive even s, cutoff >= 7 and r >= 2")
    wheel = gp.primorial(cutoff) // 6
    root = gp.mpz(3) ** (s // 2)
    stride = 72 * wheel * (root // (288 * r * wheel))
    if not stride:
        raise ValueError("Insufficient room for one stride")
    return root * root, wheel, stride


def draw(q, wheel, stride, r, below):
    """With independent exact uniform below(n) draws, sample the proved law."""
    mod = wheel // 7
    h = below(mod)
    center = 3 * stride // 8 + (q % mod) * h % mod + mod * below(stride // (4 * mod))
    # N = -1 modulo mod. The common norm-7 trace requires N = 2 modulo 7.
    offset = (center * center + h) % mod
    required = (
        ((1 + 2 * (q % 7) * (center % 7)) ** 2 + 2) * pow(4 * (q % 7) ** 2, -1, 7) % 7
    )
    small = 3 + 18 * ((required - 3) * 2 % 7)
    offset += mod * ((small - offset) * pow(mod, -1, 126) % 126)
    slots = r * stride * stride // (72 * wheel)
    top = (r * stride) ** 2 + offset + 18 * wheel * below(slots)
    return center, top


def candidate(q, top, j):
    return 4 * q * (q * (top - j * j) - j) - 1


def digest(x):
    return sha256(x.to_bytes((x.bit_length() + 7) // 8, "little")).hexdigest()


def full():
    start = process_time()
    q, wheel, stride = parameters(S, Y, R)
    assert wheel.bit_length() == WHEEL_BITS
    assert (8 * R * stride) ** 2 > q >= (4 * R * stride) ** 2
    state = gp.random_state(DRAW)
    center, top = draw(q, wheel, stride, R, lambda n: gp.mpz_random(state, n))
    built = process_time()
    assert 3 * stride <= 8 * center < 5 * stride
    assert (R * stride) ** 2 <= top < (R * stride) ** 2 + R * stride * stride // 4
    assert top % 18 == 3 and 9 * top < q and 8 * R * stride < q
    assert stride % wheel == 0
    assert (
        4 * (q % 7) ** 2 * (top % 7) - (1 + 2 * (q % 7) * (center % 7)) ** 2
    ) % 7 == 2
    slots = R * stride * stride // (72 * wheel)
    height = stride // 4
    assert slots.bit_length() > 62000001 and height.bit_length() > 55000001
    print(
        "Bits of Q, W, L, H, A",
        *(x.bit_length() for x in (q, wheel, stride, height, slots)),
    )
    print("Center digest", digest(center))
    print("Height parameter digest", digest(top))
    n = candidate(q, top, center)
    assert n % 24 == 11 and n % 7 == 2 and (n + 1) % (wheel // 7) == 0
    assert 332192852 < n.bit_length() <= 332192895
    fingerprint = digest(n)
    assert (
        fingerprint
        == "8a4d621e1b2190a071d7781f16b5b1bb0658d3f12b31a147238573c6fc4e8807"
    )
    print("Index zero bits, digest", n.bit_length(), fingerprint)
    print(
        "Construction CPU, with full-index checks",
        built - start,
        process_time() - start,
    )


def wheel_product(limit=Y):
    """Bound the finite Mertens product using only directed scalar arithmetic."""
    expected_count, cutoff = {Y: (2_063_689, 4096), 1 << 23: (564_163, 65536)}[limit]
    odds = np.ones(limit // 2, dtype=np.bool_)
    odds[0] = False
    for p in range(3, gp.isqrt(limit) + 1, 2):
        if odds[p // 2]:
            odds[p * p // 2 :: p] = False
    count = int(odds.sum()) + 1
    assert count == prime_count(limit) == expected_count
    direct = arb(2)
    for p in range(3, cutoff, 2):
        if odds[p // 2]:
            direct *= arb(p) / (p - 1)
    scale = 1 << 52
    tail = 0
    for first in range(cutoff // 2, len(odds), 1 << 19):
        p = 2 * (np.flatnonzero(odds[first : first + (1 << 19)]) + first) + 1
        tail += int((scale // p + (scale // 2) // (p * p)).sum())
    low = direct * (arb(tail) / scale).exp()
    high = direct * (arb(tail + 2 * count) / scale + arb(1) / (2 * cutoff**2)).exp()
    print("Prime count, Mertens product bounds", count, low, high)
    assert high < 31
    return count, low, high


def bounds():
    ctx.prec = 128
    base = arb(3).log() / arb(2).log()
    digits = S * 3 * arb(3).log() / arb(10).log()
    assert digits - 28 * arb(2).log() / arb(10).log() > 100000016 and digits < 100000026
    assert 110730964 < S * base < 110730965
    assert 2 * S * base < 221461929
    assert 2 * 221461929 + 2 * (S - 1) == 582650776
    assert (
        3 * 110730965 - 110730964 - (WHEEL_BITS - 1) - 59000000 - 117000000 < -2000000
    )
    assert 110730965 + 3 - 117000000 < -2000000
    assert 3 * 110730964 - 28 - 2 * 59000000 > 30000000
    count, low, high = wheel_product()
    # Union bound over all ordinary bits for a fresh uniform draw.
    logY = arb(Y).log()
    tail = 2 * arb("1.25506") / (Y * logY) - arb(count) / (Y * Y)
    rough = high * Y / (Y - 1) / (30000000 * arb(2).log())
    charge = COUNT * (tail * rough + tail**2 + arb(2) ** (-79)) + arb(2) ** (-2000000)
    print("Square tail, sieve factor, probability upper bound", tail, rough, charge)
    assert charge < arb("0.000000031")
    # Only the prime-supply calculation uses a conjectural distribution.
    for mean in (
        COUNT * low / (100000026 * arb(10).log()),
        COUNT * high / (100000016 * arb(10).log()),
    ):
        prob = arb(1)
        for bit in range(22, -1, -1):
            prob *= (1 + (-2 * mean * (1 << bit) / COUNT).exp()) / 2
        prob *= (1 + (-2 * mean / COUNT).exp()) / 2
        print("Model mean, selection, after charge", mean, 1 - prob, 1 - prob - charge)
        assert 1 - prob - charge > arb(".6022477")
    print(
        "Available seconds per query",
        [(YEAR - SETUP - 2 * cost * PROOF) // 23 for cost in (3, 4)],
    )


if __name__ == "__main__":
    begin = process_time()
    bounds()
    full()
    print("Total CPU", process_time() - begin)
