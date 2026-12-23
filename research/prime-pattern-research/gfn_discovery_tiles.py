"""Replay signed m8n8k16 column transforms and their two scalar neighbors."""

from fractions import Fraction
from functools import cache
from math import prod
from random import Random

import numpy as np

from gfn_ring_indices import PITCH, WIDTH
from gfn_skip_layers import FIELDS, K, N, R, layers
from gfn_skip_root_lift import (BASE, D, FACTORS, GUARD, TABLE, WEIGHTS, WIDE,
                                bound, center, nearest)
from gfn_skip_wings_range import swap, times
from gfn_skip_wings_small import convolution


BIAS = 0x00808080
CHUNK = 1 << 16
LIMIT = R//2


@cache
def root(q, depth, group):
    seed = next(x for x in range(2, 128) if pow(x, (q-1)//2, q) == q-1)
    index = int(f"{group:0{depth}b}"[::-1], 2)
    return pow(seed, (2*index+1)*((q-1)//(4 << depth)), q)


def matrices(q, factor):
    points = [root(q, 3, i)**2 % q for i in range(8)]
    assert len(set(points)) == 8 and all(pow(x, 8, q) == q-1 for x in points)
    forward = [[pow(x, j, q) for j in range(8)] for x in points]
    inverse = [[pow(x, -j, q)*factor % q for x in points] for j in range(8)]
    return forward, inverse


def balanced(value):
    digits = []
    for _ in range(4):
        byte = (value+128) % 256-128
        digits.append(byte)
        value = (value-byte)//256
    assert value == 0 and abs(digits[-1]) <= 34
    return digits


class Tile:
    """One field and direction, with weights ordered as warp B operands."""

    def __init__(self, q, matrix):
        self.q = q
        self.matrix = matrix
        self.reciprocal = nearest(CHUNK*R, q)
        self.bias = np.zeros((8, 4), dtype=np.int64)
        self.weights = np.zeros((2, 2, 2, 32, 4), dtype=np.int8)
        for i, row in enumerate(matrix):
            offset = center(BIAS*sum(row), q)
            low = (offset+CHUNK//2) % CHUNK-CHUNK//2
            high = (offset-low)//CHUNK
            assert abs(high) <= 8421 and abs(low) <= 32768
            self.bias[i] = low, 0, high, 0
            for j, value in enumerate(row):
                for byte in range(4):
                    digits = balanced(center(value*256**byte, q))
                    for limb, digit in enumerate(digits):
                        column = 2*(i%4)+limb%2
                        lane = 4*column+j%4
                        self.weights[i//4, limb//2, j//4, lane, byte] = digit
        assert self.weights.nbytes == 1024

    def apply(self, data, fault=None):
        words = np.asarray(data, dtype=np.int64)
        assert words.shape == (8, 8) and words.min() >= -LIMIT and words.max() < LIMIT
        packed = ((words ^ BIAS) & (R-1)).astype("<u4")
        inputs = packed.view(np.int8).reshape(8, 2, 16).astype(np.int64)
        if fault == "packing":
            inputs = inputs.reshape(8, 2, 4, 4)[:, :, :, ::-1].reshape(8, 2, 16)
        output = np.empty((8, 8, 4), dtype=np.int64)
        for half in range(2):
            rows = slice(4*half, 4*half+4)
            for pair in range(2):
                limbs = slice(2*pair, 2*pair+2)
                accum = self.bias[rows, limbs].reshape(1, 8)
                if fault == "bias":
                    accum = np.zeros_like(accum)
                for step in range(2):
                    # Lane 4g+t supplies bytes 4t..4t+3 in A row g and B column g.
                    coefficients = self.weights[half, pair, step].reshape(8, 16)
                    if fault == "weight":
                        coefficients = coefficients ^ 1
                    accum = accum + inputs[:, step] @ coefficients.T
                    assert np.max(np.abs(accum)) <= 32*128**2+32768
                # Lane 4g+t receives columns 2t and 2t+1 of row g.
                output[:, rows, limbs] = accum.reshape(8, 4, 2)
        low = output[:, :, 0]+256*output[:, :, 1]
        high = output[:, :, 2]+256*output[:, :, 3]
        quotient = (high*self.reciprocal+LIMIT)//R
        reduced = low+CHUNK*high-self.q*quotient
        hardware_low = (low+CHUNK*high) & (R-1)
        signed = ((hardware_low-self.q*quotient+LIMIT) & (R-1))-LIMIT
        assert np.array_equal(signed, reduced)
        return signed.tolist()


def ranges():
    """Uniform partial sums and signed reduction, independent of matrix entries."""
    low = 32768+32*128*(128+256*128)
    high = 8421+32*128*(128+256*34)
    caps, peaks = [], []
    for q, wide in zip(FIELDS, WIDE, strict=True):
        reciprocal = nearest(CHUNK*R, q)
        error = abs(CHUNK*R-reciprocal*q)
        assert 2*error < q and high*reciprocal+LIMIT < 1 << 63
        cap = low+(q*LIMIT+error*high)//R
        assert cap <= wide < LIMIT
        caps.append(cap)
        # Two consecutive rounded splits. Their interface feeds ordinary depth five.
        magnitude = cap
        for _ in range(2):
            magnitude += (q*LIMIT+magnitude*(q//2))//R
        assert magnitude <= layers(q, False)[5] < LIMIT
        # Opposite depth-five outputs enter the corrected depth-four join.
        before = layers(q, True)[16-4]
        pad = max(q-K, 2*(K-q))
        after = q+pad+(before*(q//2)+R-1)//R
        assert after == layers(q, True)[16-3] < LIMIT
        assert max(after, (q*LIMIT+after*(q//2))//R) < LIMIT
        peaks.append((Fraction(cap, q), magnitude, after))
    ratio = sum(Fraction(t, q) for t, q in zip(caps, FIELDS, strict=True))
    top = sum(t*w for t, w in zip(caps, WEIGHTS, strict=True))
    error, total = bound(D, WIDE)
    assert ratio < Fraction(714, 100) and top < 8*BASE == 1 << 63
    assert GUARD+error+Fraction(top*abs(D-BASE), BASE*D) < 1
    assert total < Fraction(2, TABLE)
    fraction, forward, inverse = map(max, zip(*peaks, strict=True))
    print("L, H, ratio peak, forward at 5, inverse at 3", low, high, float(fraction),
          forward, inverse)
    print("Carry cap sum, dot and projection bound", float(ratio), top, float(total))
    return caps


def forward_mask(branch, omit_flip=False):
    """Base32 input order after the upper half's depth-four orientation change."""
    flip = 0 if omit_flip else (branch >> 3) & 2
    return 4*((branch & 3) ^ flip)


def splits(values, q, i):
    """Two uncorrected scalar levels following the forward tile."""
    stride = len(values)//4
    for depth in (3, 4):
        distance = stride*(2 if depth == 3 else 1)
        for start in range(0, len(values), 2*distance):
            group = (i << (depth-3))+start//(2*distance)
            w = root(q, depth, group)
            for j in range(start, start+distance):
                x, term = values[j], times(values[j+distance], w, q)
                values[j], values[j+distance] = x+term, x-term
    assert max(map(abs, values)) <= layers(q, False)[5]


def leaves(values, q, i, fault):
    """One-word leaves, directly or via a physical depth-five pair."""
    stride = len(values)//4
    for v in range(4):
        branch = 4*i+v
        parent = swap(4, branch//2) and fault != "parent"
        j = stride*v
        if stride == 1:
            w = root(q, 4, branch//2)
            scale = pow(-w if v%2 else w, -1, q) if parent else 1
            values[j] = center(values[j]**2*scale, q)
        else:
            assert stride == 2
            w = root(q, 5, branch)
            x, y = values[j:j+2]
            if forward_mask(branch, fault == "address") & 8:
                x, y = y, x
            y *= pow(w, -1, q) if parent else w
            a, b = (x+y)**2, (x-y)**2
            values[j] = center(a+b, q)
            values[j+1] = center((a-b)*pow(w, -1, q), q)


def joins(values, q, i):
    """Two scalar inverse levels preceding the inverse tile."""
    stride = len(values)//4
    for depth in (4, 3):
        distance = stride*(2 if depth == 3 else 1)
        for start in range(0, len(values), 2*distance):
            group = (i << (depth-3))+start//(2*distance)
            switched = depth == 4 and swap(depth, group)
            w = root(q, depth, group)
            weight = w if switched else pow(w, -1, q)
            for j in range(start, start+distance):
                x, y = values[j], values[j+distance]
                plain = x+y-q if depth == 3 else x+y-((x+y)//K)*q
                term = times(x-y, weight, q, rounded=depth == 3)
                assert -LIMIT <= plain < LIMIT
                values[j], values[j+distance] = (term, plain) if switched else (plain, term)


def forward_columns(data, forward):
    width = len(data[0])//8
    state = [[[0]*width for _ in range(8)] for _ in range(8)]
    for b in range(width):
        layer = forward.apply([row[b::width] for row in data])
        for g in range(8):
            for i in range(8):
                state[g][i][b] = layer[g][i]
    for group in state:
        for i, branch in enumerate(group):
            splits(branch, forward.q, i)
    return state


def inverse_columns(state, inverse):
    for group in state:
        for i, branch in enumerate(group):
            joins(branch, inverse.q, i)
    width = len(state[0][0])
    result = [[0]*(8*width) for _ in range(8)]
    for b in range(width):
        layer = inverse.apply([[branch[b] for branch in group] for group in state])
        for g, row in enumerate(layer):
            result[g][b::width] = [x % inverse.q for x in row]
    return result


def square(data, forward, inverse, fault=None):
    state = forward_columns(data, forward)
    for group in state:
        for i, branch in enumerate(group):
            leaves(branch, forward.q, i, fault)
    return inverse_columns(state, inverse)


def replay(caps):
    rng = Random(20261221817)
    dots = squares = rejected = 0
    for q, factor, cap in zip(FIELDS, FACTORS, caps, strict=True):
        normalizer = (N//8)*prod(other for other in FIELDS if other != q)
        assert (factor*normalizer) % q == pow(R, 5, q)
        fwd, inv = matrices(q, factor)
        forward, inverse = Tile(q, fwd), Tile(q, inv)
        edges = [-LIMIT, LIMIT-1, -q, q, 0, -1, BIAS, -BIAS]
        for tile in (forward, inverse):
            for trial in range(8):
                data = [[edges[(g+j)%8] if trial == 0 else rng.randrange(-LIMIT, LIMIT)
                         for j in range(8)] for g in range(8)]
                expected = [[sum(x*a for x, a in zip(row, weights, strict=True)) % q
                             for weights in tile.matrix] for row in data]
                actual = tile.apply(data)
                assert max(abs(x) for row in actual for x in row) <= cap
                assert [[x % q for x in row] for row in actual] == expected
                dots += 64
            for fault in ("packing", "bias", "weight"):
                changed = tile.apply(data, fault)
                assert [[x % q for x in row] for row in changed] != expected
                rejected += 1
        wrong = Tile(q, matrices(q, factor+1)[1])
        for n in (32, 64):
            data = [[rng.choice((-q, q, 1-q, q-1, rng.randint(-q, q)))
                     for _ in range(n)] for _ in range(8)]
            scale = n*pow(R, 5, q)*pow(normalizer, -1, q) % q
            expected = [[scale*x % q for x in convolution(row, q)] for row in data]
            assert square(data, forward, inverse) == expected
            squares += len(data)
            mutations = [square(data, forward, wrong), square(data, forward, inverse, "parent")]
            if n == 64:
                mutations.append(square(data, forward, inverse, "address"))
            for changed in mutations:
                assert all(x != y for x, y in zip(changed, expected, strict=True))
                rejected += len(data)
    print("Signed dots, small squares and rejected mutations", dots, squares, rejected)


def slot(branch, lower, column, drop=False):
    i, v = divmod(branch, 4)
    bank = column ^ ((i & 1) << 3) ^ ((((i >> 1) ^ (0 if drop else v)) & 1) << 4)
    upper = (lower << 4) | (v << 2) | ((i >> 2) << 1) | (column >> 3)
    return 32*upper+bank


def block(forward, inverse, scale, data, omit_flip=False):
    """Run both transposes with exact length-16 polynomial squares as the interior."""
    q = forward.q
    scratch = [None]*8192
    for base in (0, 8):
        columns = [forward_columns([row[lo::16] for row in data[base:base+8]], forward)
                   for lo in range(16)]
        for lower, states in enumerate(columns):
            for g, group in enumerate(states):
                for i, words in enumerate(group):
                    for v, word in enumerate(words):
                        scratch[slot(4*i+v, lower, base+g)] = word

    # Recover the logical polynomial from the order required by the two parent swaps.
    # Center before convolution so even 16 products at the limit fit signed int64.
    assert 16*(q//2)**2 < 1 << 63
    for branch in range(32):
        parent = swap(4, branch//2)
        child = swap(5, branch)
        point = pow(root(q, 5, branch), 2, q)
        multiplier = 16*pow(point, -parent, q) % q
        for col in range(16):
            physical = [scratch[slot(branch, reg ^ forward_mask(branch, omit_flip), col)]
                        for reg in range(16)]
            logical = [center(physical[j ^ (8*parent+4*child)], q) for j in range(16)]
            product = np.convolve(logical, logical).tolist()+[0]
            coeffs = [center((product[j]+point*product[j+16])*multiplier, q)
                      for j in range(16)]
            for reg in range(16):
                scratch[slot(branch, reg ^ (8*(branch%2)), col)] = coeffs[reg ^ (8*child)]

    results = [[0]*512 for _ in range(16)]
    for lower in range(16):
        for base in (0, 8):
            states = [[[scratch[slot(4*i+v, lower, base+g)] for v in range(4)]
                       for i in range(8)] for g in range(8)]
            for g, words in enumerate(inverse_columns(states, inverse)):
                results[base+g][lower::16] = words
    mismatches = 0
    for row, result in zip(data, results, strict=True):
        reference = np.convolve(row, row).tolist()+[0]
        expected = [scale*(reference[i]-reference[512+i]) % q for i in range(512)]
        mismatches += sum(x != y for x, y in zip(result, expected, strict=True))
    return mismatches


def blocks():
    rng = Random(20261221818)
    data = [[rng.randint(-255, 255) for _ in range(512)] for _ in range(16)]
    damaged = 0
    for q, factor in zip(FIELDS, FACTORS, strict=True):
        forward, inverse = (Tile(q, matrix) for matrix in matrices(q, factor))
        scale = 512*pow(R, 5, q)*pow((N//8)*(prod(FIELDS)//q), -1, q) % q
        assert block(forward, inverse, scale, data) == 0
        if q == FIELDS[0]:
            damaged = block(forward, inverse, scale, data, omit_flip=True)
            assert damaged > 0
    print("Full block coefficients and damaged outputs in first field", 8192*len(FIELDS), damaged)


def addresses():
    outer = {}
    global_requests = shared_requests = 0
    for lower in range(16):
        for reg in range(16):
            copy, word = divmod(reg, 8)
            h, v = divmod(word, 4)
            banks, positions = set(), []
            for lane in range(32):
                g, t = divmod(lane, 4)
                i, column = t+4*h, g+8*copy
                branch = 4*i+v
                address = slot(branch, lower, column)
                assert 0 <= address < 8192 and address not in outer
                outer[address] = branch, lower, column
                banks.add(address % 32)
                positions.append((16*branch+lower, column))
            assert len(banks) == 32
            shared_requests += 2
            for pitch in (WIDTH, PITCH):
                for half in (0, 16):
                    assert len({(row*pitch+col+half)//8 for row, col in positions}) == 4
                    global_requests += 1
    assert len(outer) == 8192
    bad_banks = bad_tags = bad_flip = 0
    for forward in (True, False):
        seen = set()
        for warp in range(16):
            for reg in range(16):
                banks, corrupted = set(), set()
                for lane in range(32):
                    branch, col = divmod(32*warp+lane, 16)
                    mask = forward_mask(branch) if forward else 8*(branch%2)
                    lower = reg ^ mask
                    address = slot(branch, lower, col)
                    # Derive logical input order independently from the two parent swaps.
                    expected = 8*swap(5, branch)
                    if forward:
                        expected = 8*swap(4, branch//2)+4*swap(5, branch)
                    tag = (branch, reg ^ expected, col)
                    assert outer[address] == tag
                    bad_tags += outer[slot(branch, reg, col)] != tag
                    if forward:
                        broken = reg ^ forward_mask(branch, omit_flip=True)
                        bad_flip += outer[slot(branch, broken, col)] != tag
                    banks.add(address % 32)
                    corrupted.add(slot(branch, lower, col, True) % 32)
                    seen.add(address)
                assert len(banks) == 32
                shared_requests += 1
                bad_banks += len(corrupted) != 32
        assert len(seen) == 8192
    assert (bad_banks, bad_tags, bad_flip) == (512, 10240, 4096)
    print("Global and shared requests, damaged banks, omitted masks and omitted flip",
          global_requests, shared_requests, bad_banks, bad_tags, bad_flip)


def prices():
    """One coefficient in both directions, omitting common transfers and address work."""
    matrix = 2*128/16
    for premium in (0, 1):
        matched = (490+16+20+88*premium)/16
        # The forward hybrid has two rounded levels. The inverse keeps one fold.
        tail = (2*40+56+40+32*premium)/16
        for packed in (True, False):
            # Per direction, coefficient, bias and reciprocal loads plus six scalar roots.
            tile_loads = (3+1 if packed else 12+1)/16
            root_loads = (3 if packed else 6)/16
            ordinary = 2*(6+premium+tile_loads)+tail+2*root_loads
            additive = ordinary+matrix
            issued = ordinary-4*premium+2*4
            overlap = max(matrix, ordinary, issued/2)
            assert overlap < matched < additive
            print("High cost, packed, control, additive, ideal overlap, break-even fraction",
                  1+premium, packed, matched, additive, overlap, (additive-matched)/matrix)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic and address assertions")
    replay(ranges())
    addresses()
    blocks()
    prices()
