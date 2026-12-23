"""Recover 64-class answer tables for both axes of the same sphere at full depth."""
from hashlib import sha256
from time import process_time

from flint import ctx, nmod_poly
import numpy as np

from grid_carry_depth import SIZE as FULL, steps
from grid_cube_pole import CLASSES, POLE, distribution, power
from grid_cube_verify import DEGREE, SIZE, WIDTH, class_order, evaluate, exponential, pack
from grid_sphere_sections import TARGET
from grid_sphere_tree import tree
from proth_diffusion_orbit_trace import negative_log_quarter


def axes(unit, degree, size):
    """Invert the unprojected trace in the full character basis."""
    assert degree % 2 and 3*degree >= 2*size > degree >= size.bit_length()+1
    trace = power(unit, degree, 2*size-degree) << degree
    parity = distribution(trace, 2*size)
    result = []
    for scale in (1, -3):
        indices = [negative_log_quarter(scale*(1+4*i)**2, size.bit_length()) for i in range(size)]
        assert sorted(indices) == list(range(len(result), 2*size, 2))
        result.append(parity[indices])
    return result


def controls(unit):
    """Compare both histograms and every shifted group to literal point lists."""
    compared = 0
    groups = 0
    for m in range(3, 17):
        points = np.array(list(tree(m)))
        for size in (4, 8, 16, 32):
            d = 2*m+1
            if not 3*d >= 2*size > d >= size.bit_length()+1:
                continue
            tables = axes(unit, d, size)
            for side, coordinates in enumerate((points[:, 2], points[:, 1])):
                row = tables[side]
                c = (coordinates-1)//4 % size
                literal = np.bincount(c, minlength=size) % 2
                assert np.array_equal(row, literal)
                compared += size
                if 2*m < size:
                    continue
                for shift, width in steps(size, m):
                    if not shift:
                        continue
                    expected = np.zeros(size, np.uint8)
                    for i in range(shift+1):
                        if i & ~shift == 0:
                            expected ^= np.roll(row, -i)
                    raised = axes(unit, 2*(size-width)+1, size)
                    assert np.array_equal(expected, raised[side])
                    groups += size
    print("Small axis entries and shifted classes", compared, groups)


def twisted(data):
    """Independent blocked scalar reader using powers of five and a twisted input."""
    period = 2*SIZE
    modulus = 4*period
    k = next(i for i in range(period) if pow(5, i, modulus) == modulus-3)
    slope = (pow(5, period, modulus*period)-1)//modulus
    log = k*slope % period
    assert (-log) % period == 1475
    shift = log*pow(DEGREE, -1, period) % period
    # Multiply U by E^shift so the d-th power translates by log(-3)/4.
    unit = nmod_poly(np.unpackbits(np.frombuffer(data, np.uint8), bitorder="little")[:WIDTH].tolist(), 2)
    weight = exponential(WIDTH).pow_trunc(shift, WIDTH)
    replacement = pack(unit.mul_low(weight, WIDTH)).to_bytes(len(data), "little")
    return class_order(evaluate(replacement))


def prize(data):
    unit = int.from_bytes(data, "little")
    shift, width = next(pair for pair in steps(FULL, TARGET) if pair[0].bit_count() == 6)
    assert shift == 0x6198000 and WIDTH == 2*width-1 == 2*FULL-(2*TARGET+1)-2*shift
    assert DEGREE == (2*TARGET+1) % (2*SIZE) and WIDTH < 2*SIZE
    col, row = axes(unit, DEGREE, SIZE)
    packed = np.packbits(row, bitorder="little").tobytes()
    assert np.packbits(col, bitorder="little").tobytes() == CLASSES.read_bytes()
    assert packed == twisted(data)
    counts = np.bincount(2*col+row)
    assert counts.tolist() == [2058, 2092, 1984, 2058]
    print("Neither, row, column, both odd", counts.tolist())
    print("First 16 column and row bits", col[:16].tolist(), row[:16].tolist())
    print("Row table SHA-256", sha256(packed).hexdigest())
    repeats = FULL//SIZE//64
    guaranteed = [int(a.sum())*repeats for a in (col, row)]
    assert guaranteed == [2_069_504, 2_124_800]
    print("Disjoint hits, column, row, combined", *guaranteed, sum(guaranteed))
    # Changing the reduced degree by two tests whether the balance persists.
    totals = [sum(int(t.sum()) for t in axes(unit, d, SIZE)) for d in range(DEGREE, DEGREE+7, 2)]
    assert totals == [8192, 8188, 8226, 8124]
    print("Combined odd entries at adjacent depths", totals)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions")
    ctx.threads = 1
    start = process_time()
    data = POLE.read_bytes()
    controls(int.from_bytes(data, "little"))
    prize(data)
    print("CPU seconds", round(process_time()-start, 3))
