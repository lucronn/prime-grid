"""Compare eight-pair checksum sums with independent exact powers, without a GPU."""

from random import Random

from mersenne_native_guard_math import P, P31, ROOT, SIZE, SMALL, WIDE


MASK = (1 << 32) - 1
EXPONENTS = (369_177_121, 38*SIZE+3, P, 39*SIZE-1, 39*SIZE+1, 409_909_919)


def word_index(column, line):
    """Invert the host table: t % 5120 is the line, (t // 1024) % 1024 the column."""
    block = column*1024 + line % 1024
    for t in range(block, SIZE//2, 1024**2):
        if t % 5120 == line:
            return 2*t
    raise AssertionError("invalid pair address")


def sample_lanes(p, carry, rng):
    # Include words on both sides of every eighth-phase boundary, especially
    # F=0 and F=N-1. The two exponents 39N±1 reverse the wrap sense.
    inverse = pow(-p, -1, SIZE)
    words = [(k*(SIZE//8)+offset)*inverse % SIZE
             for k in range(8) for offset in (-2, -1, 0, 1, 2)]
    words += [0, SIZE-1] + [rng.randrange(SIZE) for _ in range(16)]
    lanes = set()
    for word in words:
        pair = word//2
        column, line = (pair//1024) % 1024, pair % 5120
        lanes.add((column, line - line % 8) if carry else (column % 128, line))
    return sorted(lanes)


def packed_seed(p, column, line, carry):
    """Read one entry of the two 655,360-element seed arrays without building them."""
    if carry:
        slot = SIZE//16 + (line//8)*1024 + column
        block, x = divmod(slot-SIZE//16, 1024)
        row = 8*block
    else:
        slot = line*128 + column
        row, x = divmod(slot, 128)
    assert 0 <= slot < SIZE//8
    # Direct PFA inverse, independent of word_index's host-order enumeration.
    binary = x*1024 + row % 1024
    pair = binary + 1024**2*((row-binary) % 5)
    return pow(ROOT, (-2*p*pair) % SIZE, WIDE)


def counters(p, order, column, line):
    """Low words from comboFracBits, pfaComboI or the carry.cl step counter."""
    fixed = ((p % SIZE) << 64)//SIZE - 1
    step = fixed >> 32
    first = word_index(column, line)
    # comboFracBits subtracts one; adding the ceil bias 0xffffffff costs one more.
    start = (first*fixed >> 32) - 2
    for i in range(8):
        if order == "carry":
            even = word_index(column, line+i)
            frac = start + 2*i*step
        else:
            even = word_index(column+128*i, line)
            if order == "fftp":
                frac = (even*fixed >> 32) - 2
            else:
                # pfaComboStep uses the positive representative of a backward step.
                frac = start + (((even-first) % SIZE)*fixed >> 32)
        yield even, frac & MASK
        yield even+1, (frac+step) & MASK


def constants(p, carry):
    # The PFA column stride adds 128*1024 + 3*1024^2 pairs modulo SIZE/2.
    # For phase offset d, w_j/w_0 = root^d/2 times 2 iff F_j >= F_0.
    stride = 2 if carry else 5*SIZE//8
    for i in range(8):
        for half in (0, 1):
            offset = i*stride + half
            d = (-p*offset) % SIZE
            yield offset, (-d-1) % 13, pow(ROOT, d, WIDE)*((WIDE+1)//2) % WIDE


def signed_fold(value):
    low, high = value & MASK, value >> 32
    return (low & SMALL) + (low >> 13) + 64*((high & SMALL)+(high >> 13)) + 257*SMALL


def values(rng, coefficients):
    # Stress signs, both encodings of zero for the low CRT limb and the
    # largest signed high limb. Keep the same redundant small residue as PRPLL.
    bits = 60 if coefficients else 39
    maximum = (1 << bits)-1
    edges = (0, 0, maximum, -maximum, -1, 1, -(1 << 32), (1 << 32)-1)
    for k in range(16):
        high = edges[k] if k < len(edges) else rng.randint(-maximum, maximum)
        if coefficients:
            low = (0, P31, P31, 1)[k] if k < 4 else rng.randint(0, P31)
            yield high*P31+low, (low & SMALL)+(low >> 13)+31*signed_fold(high)
        else:
            yield high, signed_fold(high)


def reduce_wide(value):
    assert 0 <= value < 1 << 64
    for _ in range(2):
        value = (value & MASK) + 17*(value >> 32)
    return value-WIDE if value >= WIDE else value


def check_lane(p, positions, factors, terms, seed):
    first, frac0 = positions[0]
    gap = ((MASK-frac0)*SIZE) >> 32
    # A 21 KiB split table is an alternative to one seed per physical lane.
    split = pow(ROOT, gap & 8190, WIDE)*pow(ROOT, (gap >> 13) << 13, WIDE) % WIDE
    assert gap % 2 == 0 and seed == split == pow(ROOT, (-p*first) % SIZE, WIDE)
    small = wide = direct_small = direct_wide = wraps = 0
    for (word, frac), (offset, rotation, weight), (integer, residue) in zip(
            positions, factors, terms, strict=True):
        assert word == (first+offset) % SIZE
        phase = (-p*word) % SIZE
        assert ((MASK-frac)*SIZE) >> 32 == phase
        double = int(frac <= frac0)
        assert double == int(phase >= gap)
        wraps += 1-double

        # The oracle evaluates each physical word directly, with neither
        # relative powers nor fixed-point counters.
        exact_small = pow(4096, phase, SMALL)
        exact_wide = pow(ROOT, phase, WIDE)
        direct_small += integer*exact_small
        direct_wide += integer*exact_wide
        assert (1 << (13-gap % 13+rotation+double)) % SMALL == exact_small
        assert ((seed*weight) << double) % WIDE == exact_wide

        assert 0 <= residue <= 163_295_521
        if not offset:
            small += residue
            wide += integer % WIDE
            continue
        small += (((residue << rotation) & SMALL) + (residue >> (13-rotation))) << double
        product = (integer % WIDE)*weight
        wide += ((product & MASK) + 17*(product >> 32)) << double

    assert 0 <= small <= MASK and 0 <= wide < 1 << 42
    assert ((small % SMALL) << (13-gap % 13)) % SMALL == direct_small % SMALL
    assert reduce_wide(reduce_wide(wide)*seed) == direct_wide % WIDE
    return wraps


def run():
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    assert pow(ROOT, SIZE, WIDE) == pow(4096, SIZE, SMALL) == 2
    assert 16*2*81_655_951 <= MASK and 32*(SMALL-1)*8192 <= MASK
    assert 16*2*18*MASK < 1 << 42
    rng = Random(P)
    for order in ("fftp", "carryfused", "carry"):
        lanes = wraps = 0
        for p in EXPONENTS:
            carry = order == "carry"
            factors = list(constants(p, carry))
            for column, line in sample_lanes(p, carry, rng):
                positions = list(counters(p, order, column, line))
                seed = packed_seed(p, column, line, carry)
                for coefficients in ((False, True) if order == "carryfused" else (carry,)):
                    wraps += check_lane(p, positions, factors, values(rng, coefficients), seed)
                    lanes += 1
        assert 0 < wraps < lanes*15
        print(order, "lane sums per field", lanes, "terms", 16*lanes, "wrapped", wraps)


if __name__ == "__main__":
    run()
