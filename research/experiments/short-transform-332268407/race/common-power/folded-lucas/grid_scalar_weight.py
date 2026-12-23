"""Exact scalar mask for the first cubic correction, including the prize-size query."""

from collections import Counter
from itertools import groupby

from flint import arb, ctx, nmod_poly

from grid_read_repair import correction
from grid_run_locator import BLOCK, OFFSETS, response
from grid_run_theta import odd_pairs
from proth_eta import EXPONENT
from proth_eta_window import indices


FIRST = 3*BLOCK-1-3*OFFSETS[0]


def power_f(exponent):
    """Packed coefficients of (1+x+x²)^exponent via the binary digits."""
    bits = 1
    while exponent:
        shift = exponent & -exponent
        bits ^= (bits << shift) ^ (bits << (2*shift))
        exponent -= shift
    return bits


def scalar_mask(index):
    """V_l for the requested exponent 24*index, in increasing l."""
    modulus = 1 << index.bit_length()
    exponent = (-index-pow(3, -1, modulus)) % modulus
    bits = power_f(exponent).to_bytes((2*modulus+7)//8, "little")
    return [(bits[n//8] >> (n % 8)) & 1 for n in range(index, -1, -3)]


def scalar_tree(m, k):
    """Only expand for small depths. Sibling subtrees use disjoint integer indices."""
    high = (2*k-1)//3
    modulus = 1 << high.bit_length()
    exponent = (-(2*k+1)*pow(3, -1, modulus)) % modulus
    nodes = [high-t for t in indices(power_f(exponent)) if t <= high]
    for _ in range((m-5)//2):
        nodes = [4*n+i for n in nodes for i in (-1, 0, 1) if 4*n+i >= 0]
    active = set()
    for n in nodes:
        active.symmetric_difference_update([2*n//3])
    return active


def direct_weights():
    # Work in z=w³. Form x and G₁ by fractional powers and multiply by x^24.
    limit = 192
    size = 8*limit+1
    inverse = pow(3, -1, 1 << (size+1).bit_length())
    x = nmod_poly([1, 1], 2).pow_trunc(inverse, size+1)+1
    row = x.right_shift(1).inverse_series_trunc(size).pow_trunc(inverse, size)
    step = x.pow_trunc(24, size)
    masks = [scalar_mask(i) for i in range(limit+1)]
    for l in range(limit//3+1):
        for i in range(3*l, limit+1):
            assert row[8*i] == masks[i][l]
        row = row.mul_low(step, size)
    print("Scalar weights from direct fractional expansion", sum(map(len, masks)))


def compare(m, k):
    index, remainder = divmod((k << m)-16, 24)
    assert remainder == 0
    mask = scalar_mask(index)
    assert scalar_tree(m, k) == {i for i, bit in enumerate(mask) if bit}
    coeffs = correction(1, len(mask)-1)
    result = sum(int(coeffs[i]) for i, bit in enumerate(mask) if bit) % 2

    # Independently evaluate the triangular sum using factorization of the inputs.
    j = (k-2)//3
    block = 1 << j.bit_length()
    raw = response(block, 1, block-1-j)[0]
    expected = sum(odd_pairs(1+((3*t+2) << m)) for t, bit in enumerate(raw) if bit) % 2
    assert result == expected
    print("m, k, possible positions, active, scalar", m, k, len(mask), sum(mask), result)


def actual():
    k = FIRST
    h = (EXPONENT-5)//2
    assert k == 191897 and h == 166_096_401 and h % 3 == 0
    high = (-(2*k+1)*pow(3, -1, 1 << 17)) % (1 << 17)
    assert high == 46831 and 2*high < 2*k//3 < (1 << 17)
    gate = power_f(high)
    assert gate.bit_length() == 93663 and gate.bit_count() == 17325
    f = nmod_poly([1, 1, 1], 2)
    independent = f**high
    packed = gate.to_bytes((gate.bit_length()+7)//8, "little")
    assert all(int(c) == (packed[i//8] >> (i % 8)) & 1
               for i, c in enumerate(independent))

    low = power_f(43)
    for residue in range(3):
        row = [(low >> j) & 1 for j in range(residue, 87, 3)]
        runs = Counter(len(list(items)) for bit, items in groupby(row) if bit)
        assert runs == {1: 2, 4: 2, 5: 1}
        assert sum(row) == 15
    d9 = 2*pow(4, h, 9) % 9
    index_mod3 = ((2*d9*k-2) % 9)//3
    degree_mod3 = ((2*d9+2) % 9)//3 + 2*high*d9
    assert d9 == 2 and index_mod3 == 1 and degree_mod3 % 3 == 0
    assert (low >> 1) & 1 and not (low >> 2) & 1 and (low >> 5) & 1
    assert 2*k-6*high-2 == 102806
    log2 = arb(2).log()
    for label, factor in [("active", 15), ("runs", 5)]:
        value = (arb(gate.bit_count()*factor).log()+(h-3)*arb(3).log())/log2
        print("Full log2", label, value)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Verification requires assertions")
    ctx.threads = 1
    ctx.prec = 96
    direct_weights()
    for m, k in [(5, FIRST), (11, 113), (17, 11), (19, 5)]:
        compare(m, k)
    actual()
