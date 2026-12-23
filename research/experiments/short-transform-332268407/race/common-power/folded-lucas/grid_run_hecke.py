"""Scaled checks for the support, rank and recurrence bounds on theta transfer taps."""

from math import gcd

from flint import ctx

from grid_run_inverse import inverse_ratio
from grid_run_octets import direct_taps
from grid_run_theta import K, LAYERS
from proth_eta import GEN, generator
from proth_eta_window import (
    dilate, indices, insert_row, multiply, rational_degree, section, theta,
)


def combine(rows, mask):
    result = 0
    for i in indices(mask):
        result ^= rows[i]
    return result


def first_exponents(modulus):
    """Find the first term in each relevant section of every nonempty combination."""
    width = modulus//8
    bound = modulus**3//16
    w, odd, _ = theta(bound)
    step = multiply(dilate(w, 8, bound), dilate(w, 16, bound), bound)
    powers = []
    value = odd
    for _ in range(width):
        value = multiply(value, step, bound)
        powers.append(value)
    first = {}
    for residue in range(1, modulus, 8):
        rows = [section(f, modulus, residue) for f in powers]
        first[residue] = {}
        for mask in range(1, 1 << width):
            terms = combine(rows, mask)
            assert terms
            index = (terms & -terms).bit_length()-1
            exponent = residue+modulus*index
            assert exponent <= bound and exponent % 24 == 1
            first[residue][mask] = exponent
    print("Modulus, nonzero sections, largest first exponent, bound",
          modulus, width*((1 << width)-1), max(max(row.values()) for row in first.values()), bound)
    return first


def check_support(h, taps, groups, modulus, first):
    width = modulus//8
    assert {k % modulus for k in taps if k > 1} == set(range(modulus))
    rows = [0]*width
    for j in groups:
        n, r = divmod(j-1, width)
        rows[r] |= 1 << n
    pivots = {}
    for row in rows:
        insert_row(pivots, row)
    assert len(pivots) == width
    for mask, exponent in first[h % modulus].items():
        n, remainder = divmod(h-exponent, 3*modulus)
        assert remainder == 0 and n >= 0
        assert combine(rows, mask) >> n == 1


def combined_weights(h, taps, groups):
    """Collect identical positions and test every possible subset of the nine layers."""
    masks = {}
    for t in LAYERS:
        for k in taps:
            position = 4**(t-1)*k
            masks[position] = masks.get(position, 0) | (1 << (t-1))
    assert len(masks) >= 56*len(groups)+9
    assert sorted(i//24 for i in masks if 1 < i <= h and i % 24 == 1) == groups
    generator()
    for beta in (GEN, GEN**3):
        gamma = beta**K
        assert gamma**(1 << 26) == gamma
        assert all(gamma**(1 << j) != gamma for j in (2, 13))
        sums = [gamma-gamma]
        for t in LAYERS:
            term = gamma**(t-1)
            sums += [x+term for x in sums]
        assert all(not x.is_zero() for x in sums[1:])
    print("Layer subsets per field element, distinct positions, lower bound",
          len(sums)-1, len(masks), 56*len(groups)+9)


def scaled_checks():
    first = {b: first_exponents(b) for b in (32, 64)}
    squares = [r*r for r in range(5, 132) if gcd(r, 6) == 1]
    matrices = inversions = 0
    for h, taps in direct_taps(squares).items():
        size = (h-1)//24
        groups = [k//24 for k in taps if k > 1 and k % 24 == 1]
        assert len(taps) == 1+8*len(groups)
        for modulus, table in first.items():
            if h >= modulus**3//16:
                check_support(h, taps, groups, modulus, table)
                matrices += 1
        # rational_degree runs Berlekamp-Massey starting at bit one.
        sequence = sum(1 << (size-j+1) for j in groups)
        length, _, _ = rational_degree(sequence, size)
        assert h <= 96*length+115
        if h <= 17**2:
            ratio = inverse_ratio(h+1)
            actual = ratio.pow_trunc(h, h+1)
            assert [h-i for i in range(h, -1, -1) if actual[i]] == taps
            inversions += 1
    print("Recurrences, full-rank matrices, inversions", len(squares), matrices, inversions)
    print("Last square, active taps, groups in sequence, recurrence length",
          h, len(taps), size, length)
    combined_weights(h, taps, groups)


def bounds():
    # Pole costs for the two conjugate sections of D^7 G(W^8).
    assert 4**3 == 64 and 6*4+max(64, 4+24) == 88
    assert 2*(88+9-24)-31 == 115
    # For B >= 32, 5 B²/16 + 5 B <= B²/2. Use only exponents at full size.
    assert 5*32**2//16+5*32 <= 32**2//2
    lower = 145_228_640
    exponent = (lower+4)//3
    assert 3*exponent - 4 == lower
    assert 96 < 2**7 and (2**7-96)*2**2 > 115
    print("Full log2 modulus, log2 rank, recurrence length exceeds 2^",
          exponent, exponent-3, lower-7)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Verification requires assertions")
    ctx.threads = 1
    scaled_checks()
    bounds()
