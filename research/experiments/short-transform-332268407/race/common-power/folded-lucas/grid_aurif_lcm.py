"""Certify local and whole-grid lower bounds for common exponents and moduli."""

from hashlib import sha256
from itertools import combinations
from pathlib import Path
from time import process_time

import numpy as np
from flint import fmpz_poly

from grid_aurif_tower import M, ROWS, WIDTH, first_columns


T_LOW = 83_048_224
H_LOW = 3*T_LOW + 2
N_LOW = 4*T_LOW + 4
SMOOTH_LOW = T_LOW - 11


def check_cubic():
    h = fmpz_poly([1, 3, 5, 5])
    assert h.resultant(h.derivative()) == 700
    assert [i for i in range(7) if h(i) % 7 == 0] == [1, 4]
    assert [i for i in range(49) if h(i) % 49 == 0] == [46]
    # Both homogeneous forms in u,v have degree six. Seven evaluations
    # at v=1 certify the divided-difference resultant identically.
    for u in range(-3, 4):
        divided = fmpz_poly([3, 5*(u+1), 5*(u*u+u+1)])
        assert h.resultant(divided) == 25*(5*u**6+7*u**4+4*u**3+7*u*u+5)


def survivor_mask():
    packed = np.fromfile(Path(__file__).with_name("grid_aurif_pixels.bits"), dtype=np.uint8)
    shifts = np.arange(0, 8, 2, dtype=np.uint8)
    mask = ((packed[:, None] >> shifts) & 3).reshape(len(ROWS), WIDTH)
    assert sha256(mask).hexdigest() == "bc6e0a779bd34a6b5e800f0d94992d2bbe75410a2a611de65a0d0a326b701735"
    return mask


def survivor_counts():
    mask = survivor_mask()
    counts = (mask & 1) + (mask >> 1)
    assert int(counts.sum()) == 6_902_298
    return counts


def local_examples(counts):
    starts = np.fromiter(first_columns(), dtype=np.int64)
    all_height = M*((5**(len(ROWS)-1)).bit_length()+WIDTH-1)
    print("Any pair, log2 exponent LCM exceeds", SMOOTH_LOW + 2*H_LOW - (7*all_height+6))
    print("Twins", np.count_nonzero(counts == 2), "log2 exceeds", SMOOTH_LOW + 2*H_LOW)
    for da, db, first_b in ((1, 0, 8), (3, 1, 6)):
        # A step changes the within-row offset by one of at most two amounts.
        before = starts[:len(starts)-db]
        offsets = before + da - starts[db:]
        pairs = 0
        for shift in np.unique(offsets):
            rows = np.flatnonzero(offsets == shift)
            left = counts[rows, :WIDTH-shift]
            right = counts[rows+db, shift:]
            pairs += int((left * right).sum())
        height = M if db == 0 else (40**M).bit_length()
        print("Step", (da, db), "pairs", pairs, "log2 exceeds",
              SMOOTH_LOW + 2*H_LOW - (7*height+6))
        first = first_b - ROWS.start
        steps = np.arange(32)
        rows = first + db*steps
        cols = starts[first] + da*steps - starts[rows]
        assert np.all((cols >= 0) & (cols < WIDTH))
        occupied = np.repeat(steps, counts[rows, cols]).tolist()
        loss = sum(7*height*(y-x)+6 for x, y in combinations(occupied, 2) if x != y)
        print("32 cells from", (int(starts[first]), first_b), "signed survivors", len(occupied),
              "log2 exceeds", SMOOTH_LOW + len(occupied)*H_LOW - loss)


def triangular(n):
    return n*(n+1)//2


def group_sizes(n):
    """Distinct maximum group lengths when n indices are partitioned evenly."""
    return sorted({(n-1)//groups + 1 for groups in range(1, n+1)})


def box_costs():
    """For each box count, bound the total log charge of close displacements."""
    lengths = []
    power = 1
    for _ in range(1, len(ROWS)):
        power *= 5
        lengths.append(power.bit_length())
    best = {}
    for width in group_sizes(WIDTH):
        horizontal = triangular(width-1)
        cost = horizontal
        previous = 0
        for height in group_sizes(len(ROWS)):
            for length in lengths[previous:height-1]:
                cost += 2*width*length + horizontal + triangular(max(0, width-length))
            previous = height-1
            ncols = (WIDTH-1)//width + 1
            nrows = (len(ROWS)-1)//height + 1
            boxes = ncols*nrows
            charge = 2*M*cost
            if boxes not in best or charge < best[boxes]:
                best[boxes] = charge
    # Retain only improvements over all smaller covers.
    changes = []
    for boxes, charge in sorted(best.items()):
        if not changes or charge < changes[-1][1]:
            changes.append((boxes, charge))
    return changes


def lcm_bits(changes, count, lower, roots, multiplier, keep):
    """Sum the upper bounds on layer weights above the chosen threshold."""
    tail = 0
    end = count
    for boxes, charge in reversed(changes):
        start = roots*boxes
        if start >= end:
            continue
        if start < keep:
            break
        tail += (end-start)*charge*multiplier
        end = start
    assert end == keep
    bits = (count*lower-tail)//keep+1
    print("Product lower bound, tail upper bound, threshold, bit bound",
          count*lower, tail, keep, bits)
    return bits


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    start = process_time()
    check_cubic()
    counts = survivor_counts()
    local_examples(counts)
    n = int(counts.sum())
    covers = box_costs()
    exponent = lcm_bits(covers, n, H_LOW, roots=3, multiplier=1, keep=6)
    modulus = lcm_bits(covers, n, N_LOW, roots=1, multiplier=5, keep=3)
    residue_bytes = (modulus+7)//8
    print("Fixed-width bytes per residue", residue_bytes)
    print("365-day years of writes at 320 GB/s, rounded down",
          (exponent-1)*residue_bytes // (320_000_000_000*365*86400))
    print("CPU seconds", process_time()-start)
