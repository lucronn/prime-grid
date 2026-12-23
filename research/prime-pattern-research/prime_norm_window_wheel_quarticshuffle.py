"""Independent finite-field simulation of the paired 512-point inner transform."""

from math import isqrt

import numpy as np


P = 786431
ONE = np.array([1, 0], dtype=np.int64)
I = np.array([0, 1], dtype=np.int64)
G = np.array([277563, 462606], dtype=np.int64)


def mul(a, b):
    x, y = a[..., 0], a[..., 1]
    u, v = b[..., 0], b[..., 1]
    return np.stack((x*u-y*v, x*v+y*u), axis=-1) % P


def conj(z):
    return z * [1, -1] % P


def power(x, exponent):
    result = ONE
    while exponent:
        if exponent & 1:
            result = mul(result, x)
        x = mul(x, x)
        exponent //= 2
    return result


# Binary and cubic roots for the full 512^2 by 3 transform.
OMEGA = power(G, 3)
ZETA = power(G, 512**2)
W = power(OMEGA, 512)
ROOTS = np.empty((512, 2), dtype=np.int64)
ROOTS[0] = ONE
for i in range(1, 512):
    ROOTS[i] = mul(ROOTS[i-1], W)

# The reference uses dense integer matrices. The candidate uses radix two
# inside each local transform and explicit permutations between transforms.
INDEX = np.arange(512)
MATRIX = ROOTS[np.outer(INDEX, INDEX) % 512]


def dense(rows, inverse=False):
    x, y = rows[..., 0], rows[..., 1]
    c, d = MATRIX[..., 0], MATRIX[..., 1]
    if inverse:
        d = -d
    return np.stack((x @ c - y @ d, x @ d + y @ c), axis=-1) % P


def reference(rows, u, shift):
    left, right = dense(rows)
    mate = (-INDEX-int(u != 0)) % 512
    # Separate even and odd packed components before squaring.
    partner = conj(right[mate])
    even = (left+partner)*((P+1)//2) % P
    odd = mul(partner-left, I)*((P+1)//2) % P
    common = mul(even, even)+mul(shift, mul(odd, odd))
    mixed = 2*mul(I, mul(even, odd))
    pair = np.empty_like(rows)
    pair[0] = (common+mixed) % P
    pair[1, mate] = conj(common-mixed)
    return dense(pair, inverse=True)


def eight(values, inverse=False):
    result = values[:, [0, 4, 2, 6, 1, 5, 3, 7]].copy()
    for half in (1, 2, 4):
        tiles = result.reshape(128, -1, 2*half, 2)
        step = (-256 if inverse else 256)//half
        left = tiles[:, :, :half].copy()
        right = mul(tiles[:, :, half:], ROOTS[step*np.arange(half)])
        tiles[:, :, :half] = (left+right) % P
        tiles[:, :, half:] = (left-right) % P
    return result


# Two shared rows, 128 linear threads, eight register slots per thread.
THREAD = np.arange(128)[:, None]
SLOT = np.arange(8)
LANE = THREAD % 64
LOW, HIGH = LANE % 8, LANE // 8
BASE = 512*(THREAD//64)
NATURAL = BASE+LANE+64*SLOT
FIRST = BASE+LOW+8*SLOT+64*HIGH
SECOND = BASE+(HIGH ^ LOW)+8*SLOT+64*LOW
SIDE, S = THREAD % 2, THREAD // 2
L = np.where(SIDE, 63-S, S)
PAIRED = 512*SIDE+(L ^ SLOT)+64*SLOT
NEIGHBOR = np.arange(128) ^ 1
J = np.arange(4)
PHASE_INDEX = S+64*np.where(SIDE, 7-J, J)


def transpose(v, write, read):
    scratch = np.empty((1024, 2), dtype=np.int64)
    scratch[write] = v
    return scratch[read]


def candidate(rows, u, shift, *, right_conjugate=True, modulate=True, adjoint=True):
    rows = rows.copy()
    if u == 0 and modulate:
        rows[1] = mul(rows[1], ROOTS)
    v = rows.reshape(1024, 2)[NATURAL]
    first_twist = ROOTS[8*HIGH*SLOT]
    last_twist = ROOTS[L*SLOT]
    v = transpose(eight(v), FIRST, NATURAL)
    v = transpose(eight(mul(v, first_twist)), SECOND, PAIRED)
    v = eight(mul(v, last_twist))

    phase = ((ONE+shift)*((P+1)//4) % P)[PHASE_INDEX]
    if right_conjugate:
        phase[1::2] = conj(phase[1::2])
    left, right = v[:, :4], v[NEIGHBOR, 7:3:-1]
    diff = left-conj(right)
    delta = mul(mul(diff, diff), phase)
    v[:, :4] = (mul(left, left)-delta) % P
    v[NEIGHBOR, 7:3:-1] = (mul(right, right)-conj(delta)) % P

    v = mul(eight(v, True), conj(last_twist) if adjoint else last_twist)
    v = transpose(v, PAIRED, SECOND)
    v = mul(eight(v, True), conj(first_twist))
    v = transpose(v, NATURAL, FIRST)
    flat = np.empty((1024, 2), dtype=np.int64)
    flat[NATURAL] = eight(v, True)
    output = flat.reshape(2, 512, 2)
    if u == 0 and modulate:
        output[1] = mul(output[1], conj(ROOTS))
    return output


def check_layout():
    for addresses in (FIRST, NATURAL, SECOND, PAIRED):
        assert np.array_equal(np.sort(addresses.ravel()), np.arange(1024))
        # Each 128-byte transaction touches the eight 16-byte bank groups.
        banks = (addresses % 8).reshape(16, 8, 8)
        assert np.all(np.sort(banks, axis=1) == np.arange(8)[None, :, None])
    assert np.all(THREAD[:, 0]//32 == NEIGHBOR//32)
    assert np.all(L+64*J + L[NEIGHBOR]+64*(7-J) == 511)
    assert np.array_equal(np.sort(PHASE_INDEX.ravel()), INDEX)
    # The right row represents an extra +1 frequency when u is zero.
    rows = set()
    for group in range(769):
        h, u = (0, group) if group <= 256 else (1, group-257)
        other = (-u) % 512
        mate = (511-INDEX+int(u == 0)) % 512
        assert np.all((u+512*INDEX+other+512*mate) % 512**2 == 0)
        rows.update(((h, u), ((-h) % 3, other)))
    assert len(rows) == 3*512

    # Polarized basis products for the terminal twisted convolution.
    j, k = np.indices((8, 8))
    wrapped = (j+k) % 8
    for lane in range(64):
        actual = ROOTS[(lane*(j+k-wrapped)) % 512]
        expected = np.where((j+k >= 8)[..., None], ROOTS[8*lane], ONE)
        assert np.array_equal(actual, expected)
        assert bool(np.all(actual == ONE)) == (lane == 0)


def main():
    assert not any(P % n == 0 for n in range(2, isqrt(P)+1))
    assert 2*512*P**2 < 2**63
    assert np.array_equal(power(G, P+1), ONE)
    assert np.array_equal(ROOTS[128], I)
    assert np.array_equal(power(ZETA, 3), ONE) and not np.array_equal(ZETA, ONE)
    check_layout()
    rng = np.random.default_rng(20261220692)
    checks = 0
    failures = {"right_conjugate": 0, "modulate": 0, "adjoint": 0}
    for u, h in ((256, 0), (1, 1), (511, 1), (19, 0), (0, 0), (0, 1)):
        rows = rng.integers(P, size=(2, 512, 2), dtype=np.int64)
        if h == 0 and u in (0, 256):
            rows[1] = rows[0]
        shift = mul(ROOTS, mul(power(OMEGA, u), power(ZETA, h)))
        expected = reference(rows, u, shift)
        assert np.array_equal(candidate(rows, u, shift), expected)
        checks += 1024
        for name in failures:
            if name == "modulate" and u != 0:
                continue
            wrong = candidate(rows, u, shift, **{name: False})
            differences = np.count_nonzero(np.any(wrong != expected, axis=-1))
            assert differences
            failures[name] += int(differences)
    blocks = 2*4*769
    print("Paired outputs checked", checks, "negative control differences", failures)
    print("Shared bytes removed", blocks*4*1024*16, "32-bit lane shuffles", blocks*128*8*4)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    main()
