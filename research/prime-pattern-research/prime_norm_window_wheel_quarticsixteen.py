"""Compare the interleaved terminal square with both original dense row transforms."""

from math import isqrt

import numpy as np


P = 18_874_367
ONE = np.array([1, 0], dtype=np.int64)
I = np.array([0, 1], dtype=np.int64)


def mul(a, b):
    x, y = a[..., 0], a[..., 1]
    r, s = b[..., 0], b[..., 1]
    return np.stack((x*r-y*s, x*s+y*r), axis=-1) % P


def conj(a):
    return a*[1, -1] % P


def power(x, n):
    result = ONE
    while n:
        if n & 1:
            result = mul(result, x)
        x = mul(x, x)
        n >>= 1
    return result


def sequence(root, count):
    """Form all powers by repeatedly doubling the existing run."""
    values = np.empty((count, 2), dtype=np.int64)
    values[0] = ONE
    filled = 1
    while filled < count:
        take = min(filled, count-filled)
        values[filled:filled+take] = mul(values[:take], root)
        root = mul(root, root)
        filled += take
    return values


GENERATOR = np.array([13480101, 14786370], dtype=np.int64)
if not np.array_equal(power(GENERATOR, 6*512*128), I):
    GENERATOR = conj(GENERATOR)
OMEGA = sequence(power(GENERATOR, 6), 512**2)
HALF = sequence(power(GENERATOR, 3), 2*512**2)
ZETA = sequence(power(GENERATOR, 2*512**2), 3)
ROOTS = OMEGA[::512]
SLOTS = np.arange(512)
DFT = ROOTS[np.outer(SLOTS, SLOTS) % 512]
# The prefix of the 512-point FFT computes 64-point transforms at fixed n mod 8.
PREFIX = DFT[:64, ::8]
THREAD = np.arange(128)
SIDE = THREAD//8 % 2
LANE = THREAD//16*8 + THREAD%8
X = SIDE[:, None]+2*np.arange(4)
J = np.arange(4)
# Each coordinate in a group of four belongs either to this lane or to t xor 8.
PEER = (THREAD[:, None] & ~8) + 8*(J//2)


def dense(rows, matrix, inverse=False):
    x, y = rows[..., 0], rows[..., 1]
    c, d = matrix[..., 0], matrix[..., 1]
    if inverse:
        d = -d
    return np.stack((x @ c-y @ d, x @ d+y @ c), axis=-1) % P


def original(rows, u, h):
    """Unsigned bridge, original frequency mate, direct even and odd components."""
    bridge = OMEGA[np.outer([u, -u % 512], SLOTS) % len(OMEGA)]
    left, right = dense(mul(rows, bridge), DFT)
    partner = (-SLOTS-int(u != 0)) % 512
    flipped = conj(right[partner])
    even = (left+flipped)*((P+1)//2) % P
    odd = mul(flipped-left, I)*((P+1)//2) % P
    phase = mul(OMEGA[u::512], ZETA[h])
    common = mul(even, even)+mul(phase, mul(odd, odd))
    cross = 2*mul(I, mul(even, odd))
    spectra = np.empty_like(rows)
    spectra[0] = (common+cross) % P
    spectra[1, partner] = conj(common-cross)
    return mul(dense(spectra, DFT, True), conj(bridge))


def four(v, inverse=False):
    a, b, c, d = v.transpose(2, 0, 1, 3)
    rotated = mul(b-d, -I if inverse else I)
    return np.stack((a+c+b+d, a-c+rotated, a+c-b-d, a-c-rotated), axis=2) % P


def exchange(v):
    # v[t, r%2, a] -> output[t', a%2, r]. Four values cross lanes.
    return v[PEER[:, None, :], J%2, (2*SIDE[:, None]+np.arange(2))[:, :, None]]


# Preapply the two nontrivial eighth turns at a=2 to balance warp costs.
OWNED = 2*SIDE[:, None, None]+np.arange(2)[None, :, None]
PRE = np.where(J == 2, OWNED*J, 0)
POST = np.where(OWNED == 2, 0, OWNED*J)
PRE_ROOTS = ROOTS[32*PRE]
POST_ROOTS = ROOTS[32*POST]

# One shared address per lane and visit. Coefficients differ by physical group.
EXPONENTS = LANE[:, None]*(2*X+1)
REAL = np.unique(EXPONENTS)
DIFF = np.union1d(REAL, (REAL+256)%1024)
ADDRESSES = (np.searchsorted(REAL, EXPONENTS),
             REAL.size+np.searchsorted(DIFF, EXPONENTS),
             REAL.size+np.searchsorted(DIFF, (EXPONENTS+256)%1024))
MAP = (ADDRESSES[0] | (ADDRESSES[1]<<10) | (ADDRESSES[2]<<20)).astype(np.uint32)


def pack(alpha):
    constant = mul(-I, alpha[0])
    real = mul(constant, HALF[512*REAL])[:, 0]
    values = mul(constant, HALF[512*DIFF])
    table = np.concatenate((real, (values[:, 1]-values[:, 0]) % P))
    return tuple(table[(MAP>>offset) & 1023] for offset in (0, 10, 20))


def product(z, table, inverse=False):
    x, y = z[..., 0], z[..., 1]
    c, difference, total = table
    if inverse:
        common = c*(x+y)
        return np.stack((common+difference*y, common-total*x), axis=-1) % P
    common = c*(x-y)
    return np.stack((common-difference*y, total*x-common), axis=-1) % P


def sectors():
    # Per group and direction. Count aligned 32-byte sectors for scalar
    # loads issued separately by 4 warps on each of the four visits.
    assert REAL.size == 340 and DIFF.size == 580
    assert all(np.array_equal((MAP>>k)&1023, address)
               for k, address in zip((0, 10, 20), ADDRESSES, strict=True))
    def issued(addresses, words):
        return sum(len(np.unique(warp//words)) for a in addresses for warp in a.T.reshape(-1, 32))

    direct = np.arange(512).reshape(4, 128).T
    # Lay out the same first occurrence next to its peers in the warp.
    flat = np.stack(ADDRESSES).transpose(2, 0, 1).reshape(-1)
    _, first = np.unique(flat, return_index=True)
    layout = np.argsort(np.argsort(first))
    reordered = tuple(layout[a] for a in ADDRESSES)
    assert np.array_equal(np.sort(layout), np.arange(920))
    print("Packing unique words, map bytes, direct/packed unique sectors",
          layout.size, MAP.nbytes, 3*512//4, layout.size//4)
    print("Issued direct, sorted, first-use, address map sectors",
          issued([direct]*3, 4), issued(ADDRESSES, 4), issued(reordered, 4), issued([direct], 8))


def terminal(v):
    v = mul(four(v), PRE_ROOTS)
    spectrum = four(mul(exchange(v), POST_ROOTS))
    v = mul(four(mul(spectrum, spectrum), True), conj(POST_ROOTS))
    return four(mul(exchange(v), conj(PRE_ROOTS)), True)


def bridge_pair(u, h, fault=None):
    left = u if u <= 256 else u-512
    opposite = -u % 512
    right = opposite if opposite <= 256 else opposite-512
    bridge = OMEGA[np.outer([left, right], SLOTS) % len(OMEGA)]
    # Both sides address the same physical column at u=256.
    if u == 256 and fault != "exception":
        bridge[1] = mul(bridge[1], conj(ROOTS))
    phase_u = u if fault == "sign" else left
    alpha = mul(HALF[(phase_u+512*LANE) % len(HALF)], ZETA[(2*h) % 3])
    if fault == "phase":
        alpha = mul(alpha, ROOTS[1])
    return bridge, alpha


def paired(rows, u, h, fault=None):
    bridge, alpha = bridge_pair(u, h, fault)
    rows = mul(rows, bridge)
    if fault != "conjugation":
        rows[1] = conj(rows[1])
    partial = dense(rows.reshape(2, 64, 8, 2).swapaxes(1, 2), PREFIX)
    left, right = partial[:, X, LANE[:, None]]
    twiddle = ROOTS[LANE[:, None]*X]
    table = pack(alpha)
    d = np.stack((mul(left+right, twiddle), product(left-right, table)), axis=1)
    result = terminal(d)
    even = mul(result[:, 0], conj(twiddle))
    odd = product(result[:, 1], table, inverse=True)
    partial[0, X, LANE[:, None]] = (even+odd) % P
    partial[1, X, LANE[:, None]] = (even-odd) % P
    rows = dense(partial, PREFIX, True).swapaxes(1, 2).reshape(2, 512, 2)
    rows[1] = conj(rows[1])
    return mul(rows, conj(bridge))


def check_indices():
    assert all(P % i for i in range(2, isqrt(P)+1))
    assert 2*512*P**2 < 2**63
    assert np.array_equal(ROOTS[128], I) and np.array_equal(HALF[::2], OMEGA)
    assert np.array_equal(power(ZETA[1], 3), ONE) and np.any(ZETA[1] != ONE)
    assert np.array_equal(mul(HALF[-1], HALF[1]), ONE)
    assert np.array_equal(mul(HALF, conj(HALF)), np.broadcast_to(ONE, HALF.shape))
    assert np.array_equal(np.sort((LANE[:, None]+64*X).ravel()), SLOTS)
    assert np.all(PEER//32 == THREAD[:, None]//32)
    assert np.all(np.sum(PEER != THREAD[:, None], axis=1) == 2)
    banks = ((LANE[:, None]^X) % 8).reshape(16, 8, 4)
    assert np.all(np.sort(banks, axis=1) == np.arange(8)[None, :, None])
    indices = np.arange(1024).reshape(128, 2, 4)
    assert np.array_equal(exchange(exchange(indices)), indices)
    covered = set()
    z = np.random.default_rng(20261220790).integers(P, size=(128, 4, 2), dtype=np.int64)
    for group in range(769):
        h, u = (0, group) if group <= 256 else (1, group-257)
        covered.update(((u, h), (-u % 512, -h % 3)))
        bridge, alpha = bridge_pair(u, h)
        assert np.array_equal(conj(bridge[0]), bridge[1])
        signed = u if u <= 256 else u-512
        want = mul(OMEGA[(signed+512*LANE) % len(OMEGA)], ZETA[h])
        assert np.array_equal(mul(alpha, alpha), want)
        direct = mul(mul(-I, alpha[:, None]), ROOTS[LANE[:, None]*X])
        table = pack(alpha)
        assert np.array_equal(product(z, table), mul(z, direct))
        assert np.array_equal(product(z, table, True), mul(z, conj(direct)))
    assert len(covered) == 3*512
    # Identity and quarter turns cost zero, eighth turns two, general turns three.
    def price(exponents):
        return np.where(exponents%4 == 0, 0, np.where(exponents%2 == 0, 2, 3))
    products = (price(PRE)+price(POST)).sum(axis=(1, 2))
    assert np.all(products == 10)
    print("Physical groups, phase squares, scalar products per lane per FFT16", 769, 769*128, products[0])


def main():
    check_indices()
    sectors()
    random = np.random.default_rng(20261220786)
    outputs = 0
    faults = {name: [0, 0] for name in ("phase", "exception", "conjugation", "sign", "scale")}
    for h, offsets in ((0, (0, 1, 7, 129, 255, 256)), (1, (0, 1, 127, 255, 256, 257, 384, 511))):
        for u in offsets:
            rows = random.integers(0, P, size=(2, 512, 2), dtype=np.int64)
            if h == 0 and u in (0, 256):
                rows[1] = rows[0]
            answer = original(rows, u, h)
            expected = 8*answer % P
            raw = paired(rows, u, h)
            assert np.array_equal(raw, expected)
            assert np.array_equal(raw*pow(8, -1, P) % P, answer)
            outputs += 1024
            for name, counts in faults.items():
                if (name == "exception" and u != 256) or (name == "sign" and u <= 256):
                    continue
                if name == "scale":
                    different = np.count_nonzero(np.any(raw != answer, axis=-1))
                else:
                    different = np.count_nonzero(np.any(paired(rows, u, h, name) != expected, axis=-1))
                assert different > 0
                counts[0] += int(different)
                counts[1] += 1024
    print("Output pairs, negative controls", outputs, faults)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
