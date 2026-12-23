"""Replay a tiled signed-byte quotient matrix for the eleven-field GFN carry."""

from random import Random

import numpy as np

from gfn_dither import (
    AXES, COFACTORS, FIELDS, HIGH, LOW, Plan, SCALE, SPLIT, TABLE,
    carry, center, dot, shift, square,
)

R = 1 << 32
MASK = 0x00808080
SMALL = 6_507_000_000
PLANES = 4
WORDS = 12
INNER = PLANES * WORDS
TILE = 8
WARP = 32


def signed_bytes(value, mask=MASK):
    # Flipping bit seven on each unsigned input byte subtracts 128.
    word = value ^ mask
    return [((word >> bit) + 128) % 256 - 128 for bit in range(0, 32, 8)]


def constants(plan, rows):
    expanded = [[weight * 256**k for weight in row for k in range(PLANES)]
                for row in plan.matrix[:rows]]
    return pack_columns(expanded, [True, True, True, False] * WORDS)


def pack_columns(expanded, unsigned, fields=FIELDS):
    # Columns are paired so a lane owns both limbs of a 16-bit chunk.
    # Each group of four fields uses one low and one high output tile.
    columns = []
    for q, row in zip(fields[:len(expanded)], expanded, strict=True):
        parts = []
        for weight in row:
            x = center(weight, q)
            digits = []
            for _ in range(PLANES):
                byte = (x + 128) % 256 - 128
                digits.append(byte)
                x = (x - byte) // 256
            assert x == 0
            parts.append(digits)
        columns.append(parts)
    while len(columns) % 4:
        columns.append([[0] * PLANES for _ in range(INNER)])
    matrix = np.array(columns, dtype=np.int64).reshape(-1, 4, INNER, 2, 2)
    packed = matrix.transpose(0, 3, 2, 1, 4).reshape(-1, INNER, TILE)
    bias = 128 * packed[:, unsigned, :].sum(axis=1)
    # Make the lower 16-bit chunk nonnegative before the wide multiply-add.
    # These terms cancel because 256 * 2^21 = 65536 * 256 * 32.
    bias[0::2, 1::2] += 1 << 21
    bias[1::2, 1::2] -= 32
    return packed, bias


def transpose_quad(block):
    """Three XOR shuffles between two lane-dependent register permutations."""
    lanes, regs = np.indices((4, 4))
    rotated = block[lanes, regs ^ lanes]
    exchanged = rotated[lanes ^ regs, regs]
    return exchanged[lanes, regs ^ lanes]


def vector_control():
    """Check a shared-memory 4x4 transpose using four 8x8 halfword matrices."""
    source = np.arange(WARP * 4).reshape(WARP, 4)
    shared = np.empty((4, 8, 4), dtype=np.int64)
    for lane in range(WARP):
        group, slot = divmod(lane, 4)
        shared[slot, group ^ (slot << 1)] = source[lane]
    returned = np.empty_like(source)
    for lane in range(WARP):
        group, slot = divmod(lane, 4)
        for matrix in range(4):
            returned[lane, matrix] = shared[matrix, group ^ (matrix << 1), slot]
    for base in range(0, WARP, 4):
        assert np.array_equal(returned[base:base+4], source[base:base+4].T)
    for start in range(0, WARP, 8):
        # Each aligned 16-byte row spans four consecutive banks.
        stores = [(lane//4) ^ ((lane%4) << 1) for lane in range(start, start+8)]
        loads = [(lane%8) ^ ((lane//8) << 1) for lane in range(start, start+8)]
        assert sorted(stores) == sorted(loads) == list(range(8))
    print("Vector transpose and bank permutations", source.size, "words")


def chunks_by_lane(weights, packed, bias, *, mutation=False, last_mask=MASK):
    # Start with one digit's twelve words in each lane. The MMA A fragment
    # needs four different words of the same digit in each four-lane group.
    assert len(weights) == WARP
    fragments = np.empty((4, TILE, INNER), dtype=np.int64)
    for group in range(TILE):
        for start in range(0, WORDS, 4):
            block = weights[group*4:group*4+4, start:start+4]
            transposed = transpose_quad(block)
            for lane in range(4):
                mask = last_mask if start+lane == WORDS-1 else MASK
                for digit in range(4):
                    pos = 4 * (start + lane)
                    fragments[digit, group, pos:pos+4] = signed_bytes(
                        int(transposed[lane, digit]), mask
                    )
    # Four sets of eight digits. All accumulator values are checked before
    # treating them as signed 32-bit values. Tensor instructions are emulated.
    output = np.empty((4, TILE, len(packed), 4), dtype=np.int64)
    for digit in range(4):
        partial = np.broadcast_to(bias[:, None, :], (len(packed), TILE, TILE)).copy()
        for start in range(0, INNER, 16):
            span = slice(start, start+16)
            partial += fragments[digit, :, span] @ packed[:, span, :]
            assert np.abs(partial).max() < 1 << 31
        halves = partial[:, :, 0::2] + 256 * partial[:, :, 1::2]
        assert np.abs(halves).max() < 1 << 31
        if not mutation:
            assert 0 < halves[0::2].min() <= halves[0::2].max() < 1 << 30
        output[digit] = halves.transpose(1, 0, 2)
    return output


def execute(weights, packed, bias, *, mutation=False):
    output = chunks_by_lane(weights, packed, bias, mutation=mutation)
    chunks = np.empty((WARP, len(packed), 4), dtype=np.int64)
    for group in range(TILE):
        for batch in range(len(packed)):
            block = output[:, group, batch, :].T
            chunks[4*group:4*group+4, batch] = transpose_quad(block)
    return (chunks[:, 0::2] + 65536 * chunks[:, 1::2]).reshape(WARP, -1)


def montgomery(value, q):
    correction = center(value * (2 - q), R)
    assert (value - correction*q) % R == 0
    result = (value - correction*q) // R
    assert -(1 << 31) < result < 1 << 31
    return result


def controls(plan, rng):
    endpoints = [-(1 << 31), (1 << 31)-1, -1, 0, 1, -128, 127, 128]
    weights = np.array([[x] * WORDS for x in endpoints] + [
        [rng.randrange(-(1 << 31), 1 << 31) for _ in range(WORDS)]
        for _ in range(WARP - len(endpoints))
    ], dtype=np.int64)
    packed, bias = constants(plan, 11)
    full = execute(weights, packed, bias)
    assert np.array_equal(execute(weights, *constants(plan, 8)), full[:, :8])
    assert not full[:, 11].any()
    for i, word in enumerate(weights.tolist()):
        for j, q in enumerate(FIELDS):
            reference = dot(word, plan.matrix[j])
            assert (int(full[i, j]) - reference) % q == 0
    for bad in (execute(weights, packed, 0*bias, mutation=True),
                execute(weights, -packed, bias, mutation=True),
                execute(weights, np.roll(packed, 1, axis=1), bias, mutation=True)):
        assert np.any((bad[:, :11] - full[:, :11]) % FIELDS)


def trajectory(plan, rng):
    digits = [rng.randrange(-plan.base//2, plan.base//2) for _ in range(WARP)]
    packed, bias = constants(plan, 11)
    for _ in range(4):
        draws = [rng.randrange(TABLE) for _ in digits]
        expected = carry(plan, digits, draws)
        coeffs = square(digits)
        weights = [plan.weights(c, c & 1) for c in coeffs]
        slopes = [dot(w, [hi*SPLIT+lo for hi, lo in plan.slope]) for w in weights]
        fractions = [dot(w, [hi*SPLIT+lo for hi, lo in plan.frac]) for w in weights]
        small = [(f+s+u*(SCALE//TABLE))//SCALE
                 for f, s, u in zip(fractions, shift(slopes), draws, strict=True)]
        assert max(map(abs, small)) <= SMALL
        result = execute(np.array(weights, dtype=np.int64), packed, bias)
        for j, q in enumerate(FIELDS):
            quotients = [montgomery(int(x)+s, q)
                         for x, s in zip(result[:, j], small, strict=True)]
            raw = center(plan.scale * COFACTORS[j] * pow(R, -1, q), q)
            cancel = center(-plan.base, q)
            for i, prev in enumerate(shift(quotients)):
                z = quotients[i]
                assert (z*R-dot(weights[i], plan.whole)-small[i]) % q == 0
                out = montgomery(weights[i][j]*raw + z*cancel + prev, q)
                assert (out*R*R - expected[i]) % q == 0
        digits = expected


def ranges():
    # Include biases before any products, arbitrary signed 32-bit words and
    # the scalar correction. The final emit uses centered actual lift words.
    partial = (INNER + 3*WORDS) * 128**2
    assert partial + (1 << 21) < 1 << 31
    assert 257*partial < 1 << 29
    for q in FIELDS:
        bound = WORDS*(3*255+128)*(q//2) + SMALL
        assert bound < 1 << 63
        quotient = (2*bound + q*R) // (2*R)
        assert quotient < 1 << 31
        assert (q//2)**2 + quotient*(q//2+1) < R*q//2
    print("Bounds per byte and signed chunk", partial, partial*257)


def price():
    # Two binary swap layers in each of two permutations plus three shuffles.
    transpose = 2*2*4 + 3
    for rows in (8, 11):
        groups = (rows+3)//4
        tensor_macs = 4 * groups * TILE * TILE * 2 * INNER // WARP
        assembly = 8*groups + 2*rows
        incoming = WORDS + 3*transpose
        outgoing = groups * 2 * transpose
        scalar = 24 * rows
        extra = assembly + incoming + outgoing
        print("Rows, paired, byte MACs, assembly, input, output",
              rows, scalar, tensor_macs, assembly, incoming, outgoing)
        for ratio in (8, 16, 32):
            work = tensor_macs / ratio + extra
            print("Exchange, total, saving %", ratio, work, round(100*(1-work/scalar), 3))
        transfers = 3 + 2*groups
        vector_issue = tensor_macs/16 + assembly + WORDS + 2*transfers
        traffic = transfers*2*16
        print("Vector issue ideal, bytes per digit, remaining to 90% gate",
              vector_issue, traffic, round(.9*scalar-vector_issue, 2))
        print("Vector additive proxy", vector_issue - 2*transfers + traffic/2)
        print("Minimum shared overlap fraction at 64 int / 128 bytes",
              round(1 - (.9*scalar - vector_issue + 2*transfers)/(traffic/2), 5))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    rng = Random(2026122139)
    ranges()
    vector_control()
    for d in (LOW, *AXES, HIGH):
        for multiplier in (1, 3):
            plan = Plan((d << 8)**4, multiplier)
            controls(plan, rng)
            trajectory(plan, rng)
            print("Passed", d, multiplier)
    print("Edge and trajectory field checks", 8*WARP*11, 8*4*WARP*11)
    price()
