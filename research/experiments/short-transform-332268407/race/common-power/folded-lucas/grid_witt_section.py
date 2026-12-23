"""Direct even sections of the Artin–Hasse readout, with support and rank controls."""
from math import isqrt
from time import process_time

from flint import ctx
import numpy as np

from grid_igusa_witt import BITS, LIMIT, artin_hasse, multiply, traces, transfer
from grid_run_theta import odd_pairs
from grid_sphere_sections import TARGET, normalized, reduced, residues, transform
from proth_diffusion_orbit_trace import negative_log_quarter, unit_root


def exponents(m):
    """Recover the odd-weight terms by factoring each eligible complement."""
    q = 1 << (2*m+1)
    for positive in range(1, isqrt(4*q)+1, 2):
        if positive % 3 and odd_pairs(4*q-positive*positive):
            z = positive if positive % 4 == 1 else -positive
            yield negative_log_quarter(unit_root(z, q, BITS), BITS)


def branch_checks():
    """Compare the packed transfer's actual even sections with explicit filters."""
    series = artin_hasse()
    powers = [1]
    for _ in range(1, LIMIT):
        powers.append(multiply(powers[-1], series))
    tau = sum(1 << (1 << j) for j in range(BITS))
    checked = ones = 0
    for m, value in enumerate(traces(*transfer(series), 7)):
        if m < 2:
            continue
        labels = list(exponents(m))
        for precision in range(3, min(BITS-1, 2*m-1)+1):
            for c in (1, 3):
                shift = c << (precision-2)
                raw = multiply(multiply(tau, powers[shift]), value)
                for level in range(1, precision+1):
                    modulus = 1 << level
                    keep = sum(1 << k for k in range(0, LIMIT, modulus))
                    selected = 0
                    for label in labels:
                        if (label+shift) % modulus == 0:
                            selected ^= powers[label]
                    tau_power = sum(1 << (1 << j) for j in range(level, BITS))
                    expected = multiply(multiply(tau_power, powers[shift]), selected)
                    assert raw & keep == expected
                    checked += 1
                    ones += (expected >> modulus) & 1
    print("Shifted even sections and nonzero leading bits", checked, ones)


def minimum_order(support, width):
    """Minimum numeric monomial mask degree of the zero indicator on support."""
    assert 0 in support
    result = 0
    for exponent in reversed(range(width)):
        half = 1 << exponent
        low = {i for i in support if i < half}
        high = {i-half for i in support if i >= half}
        if 0 in high:
            result += half
            support = low & high
        else:
            support = low | high
    return result


def direct_rank(support, width):
    """Stop at the first binary binomial row spanning the zero indicator."""
    size = 1 << width
    active = sum(1 << i for i in support)
    one_masks = []
    for i in range(width):
        step = 1 << i
        one_masks.append(((1 << size)-1)//((1 << step)+1) << step)
    pivots = {}
    for idx in range(size):
        row = active
        for i, mask in enumerate(one_masks):
            if idx >> i & 1:
                row &= mask
        while row:
            pivot = row.bit_length()-1
            if pivot == 0:
                return idx
            if pivot not in pivots:
                pivots[pivot] = row
                break
            row ^= pivots[pivot]
    raise AssertionError("Missing zero indicator")


def actual_support():
    """Use only the first mask of the short tree replay, stopping at X^1024."""
    depth = reduced(TARGET, 512)
    _, row = next(residues(1024, [depth]))
    prefix = normalized(depth, row)
    offset = TARGET % 512
    assert depth+(511-offset) < len(row)
    moments = np.array([0 if k < offset else (prefix >> (k-offset)) & 1
                        for k in range(512)], dtype=np.uint8)
    low = transform(moments)
    assert low.sum() == 254 and low[0] == 1
    support = {negative_log_quarter(1+4*i, 12) for i in range(4096) if low[i % 512]}
    assert len(support) == 2032
    bound = minimum_order(support, 12)
    assert bound == direct_rank(support, 12) == 3794
    print("Forced classes at 12 bits, minimum order on those classes", len(support), bound)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions")
    ctx.threads = 1
    start = process_time()
    branch_checks()
    actual_support()
    print("CPU seconds", round(process_time()-start, 3))
