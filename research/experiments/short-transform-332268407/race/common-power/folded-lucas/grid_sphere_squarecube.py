"""A fixed 92-bit parity sum over the ordinary square series on a Boolean cube."""

from collections import Counter
from functools import cache
from itertools import combinations
from math import comb

from flint import arb, ctx, fmpz_mod_poly_ctx, fq_default_ctx, fq_default_poly_ctx

from grid_sphere_square import HIGH, J_BITS, LOW, Y
from proth_binary_syndrome import BITS, MASK, REDUCTION, multiply, tag

SIZE = 5_193_727


def energy(last):
    """Count ordered equal pair sums on [0,last], with no carries between bits."""
    states = Counter({15: 1})
    for bit in reversed(range(last.bit_length())):
        ceiling = 15 if last & (1 << bit) else 0
        next_states = Counter()
        for tight, count in states.items():
            for column in (0, 5, 6, 9, 10, 15):
                if tight & column & ~ceiling:
                    continue
                next_states[tight & ~(column ^ ceiling)] += count
        states = next_states
    return sum(states.values())


def bounds():
    """Use the finite wheel and size bounds of grid_sphere_square."""
    ctx.prec = 144
    assert BITS == 23 and SIZE <= MASK and 26 < 2**23
    assert 2 * (81 - J_BITS + 224) + HIGH - (110730236 - 6) < 0
    assert 96 < 2 ** (224 - 200)
    assert sum(comb(SIZE, k) for k in range(1, 5)) < 2**92
    low = arb("30.86403435") / (HIGH * arb(2).log())
    high = arb("30.86403531") / (LOW * arb(2).log())
    total = energy(SIZE)
    diagonal = 2 * (SIZE + 1) ** 2 - (SIZE + 1)
    dependent, remainder = divmod(total - diagonal, 8)
    assert not remainder and dependent == 23_512_898_574_077_952
    raw = (
        SIZE * low
        - comb(SIZE, 2) * high**2
        + comb(SIZE, 3) * low**3
        - comb(SIZE, 4) * high**4
    )
    loss = dependent * high**3
    squares = SIZE * (
        arb("30.86403531") / ((LOW - 161) * arb(2).log() * Y) + 62 * arb(2) ** -80
    )
    floor = raw - loss - squares - arb(2) ** -100
    print("Energy, dependent cap", total, dependent)
    print(
        "Independent terms, dependence, square loss, selection",
        raw,
        loss,
        squares,
        floor,
    )
    assert floor > arb(".5002340")


def powers(label):
    """Pack the first, third, fifth and seventh powers over the 23-bit field."""
    first_two = tag(label)
    square = multiply(label, label)
    fifth = multiply(first_two >> BITS, square)
    seventh = multiply(fifth, square)
    return first_two | (fifth << (2 * BITS)) | (seventh << (3 * BITS))


@cache
def coefficients(width):
    """Boolean polynomial of the four packed field powers, of degree at most three."""
    result = {}
    for order in (1, 2, 3):
        for bits in combinations(range(width), order):
            mask = sum(1 << bit for bit in bits)
            value = powers(mask)
            subset = (mask - 1) & mask
            while subset:
                value ^= result[subset]
                subset = (subset - 1) & mask
            result[mask] = value
    return result


def read(section, strides, last=SIZE):
    """Bit j of section is the mark at the origin plus j. Retain label multiplicity."""
    width = len(strides)
    if not (0 < last < 1 << width <= 1 << BITS) or min(strides) < 0:
        raise ValueError("Incompatible labels or negative stride")
    if section < 0:
        raise ValueError("The section is an unsigned bit vector")
    weights = coefficients(width)
    value = 0

    def fold(row, depth, mask, fixed):
        # At a leaf the remaining high bits are constant throughout this block.
        nonlocal value
        if not row:
            return
        if not depth:
            if row & 1:
                for size in range(min(len(fixed), 3 - mask.bit_count()) + 1):
                    for extra in combinations(fixed, size):
                        value ^= weights.get(mask | sum(extra), 0)
            return
        bit, shift, keep = steps[depth - 1]
        shifted = row >> shift
        fold((row ^ shifted) & keep, depth - 1, mask, fixed)
        if mask.bit_count() < 3:
            fold(shifted & keep, depth - 1, mask | bit, fixed)

    # Partition [0,last] into aligned blocks. Label zero carries weight zero.
    # Each block has free low bits and a fixed prefix of high bits.
    end = last + 1
    for width_free in reversed(range(end.bit_length())):
        if not end & (1 << width_free):
            continue
        fixed = tuple(1 << j for j in range(width_free + 1, width) if end & (1 << j))
        offset = sum(strides[bit.bit_length() - 1] for bit in fixed)
        steps = []
        length = 1
        for shift, bit in sorted((strides[j], 1 << j) for j in range(width_free)):
            steps.append((bit, shift, (1 << length) - 1))
            length += shift
        fold((section >> offset) & ((1 << length) - 1), width_free, 0, fixed)
    return value


@cache
def field_context():
    modulus = fmpz_mod_poly_ctx(2)([(REDUCTION >> j) & 1 for j in range(BITS + 1)])
    field = fq_default_ctx(modulus=modulus, fq_type="FQ_NMOD")
    return field, fq_default_poly_ctx(field)


def locator(sums, degree, ring):
    """Solve the degree-by-degree moment system for the monic root polynomial."""
    rows = [sums[i + 1 : i + degree + 2] for i in range(degree)]
    for j in range(degree):
        pivot = next((i for i in range(j, degree) if not rows[i][j].is_zero()), None)
        if pivot is None:
            return None
        rows[j], rows[pivot] = rows[pivot], rows[j]
        rows[j] = [x / rows[j][j] for x in rows[j]]
        for i in range(degree):
            if i != j:
                factor = rows[i][j]
                rows[i] = [
                    x + factor * y for x, y in zip(rows[i], rows[j], strict=True)
                ]
    return ring([row[-1] for row in rows] + [1])


def decode(word, last=SIZE):
    """Recover at most four nonzero labels. Verify the selected candidate separately."""
    if not 0 <= word < 1 << (4 * BITS):
        raise ValueError("Expected a 92-bit word")
    if not word:
        return ()
    field, ring = field_context()
    sums = [field(0)]
    for k in range(1, 9):
        if k % 2 == 0:
            sums.append(sums[k // 2] ** 2)
        else:
            item = (word >> (BITS * (k // 2))) & MASK
            sums.append(field([(item >> j) & 1 for j in range(BITS)]))
    for degree in (4, 3, 2, 1):
        polynomial = locator(sums, degree, ring)
        if polynomial is None:
            continue
        labels = sorted(
            sum(int(v) << j for j, v in enumerate(root.to_list()))
            for root, _ in polynomial.roots()
        )
        if len(labels) != degree or not (1 <= labels[0] <= labels[-1] <= last):
            continue
        check = 0
        for label in labels:
            check ^= powers(label)
        if check == word:
            return tuple(labels)
    return None


if __name__ == "__main__":
    bounds()
