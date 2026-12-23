"""Check the two norm counts and the exceptional column of the seven-grid rotation."""
from math import isqrt
from time import process_time

from flint import ctx
import numpy as np

from grid_run_theta import odd_pairs
from grid_seven_rotation import histograms, points, root
from grid_sphere_sections import transform


def three_tree(last):
    """Generate 7x²+y²+3z²=2^(2m+3) using the one- and three-step maps."""
    levels = [[] for _ in range(last + 4)]
    levels[1].append(np.array([[1, -5, 0]]))
    levels[3].append(np.array([[-7, 11, 4], [5, -17, 4]]))
    for m in range(1, last+1):
        triples = np.vstack(levels[m])
        levels[m].clear()
        x, y, z = triples.T
        assert np.all(7*x*x+y*y+3*z*z == 1 << (2*m+3))
        assert np.all((x % 4 == 1) & ((y-3*x) % 8 == 0) & (z % 4 == 0))
        yield m, triples
        if m < last:
            direct = np.column_stack((-(3*x+y)//2, (7*x-3*y)//2, 2*z))
            levels[m+1].append(direct)
        if m+3 <= last:
            for sign in (1, -1):
                h = y + 3*sign*z
                height = 4*abs(y-sign*z)
                for eps in (1, -1):
                    child = np.column_stack((h-6*eps*x, 3*h+14*eps*x, height))
                    levels[m+3].append(child if sign == 1 else child[z != 0])


def literal_three(m):
    """Direct positive-square enumeration with signs chosen after solving."""
    power = 1 << (2*m+3)
    triples = set()
    for label in range(1, isqrt(power//7)+1, 2):
        x = label if label % 4 == 1 else -label
        n = power-7*x*x
        for z in range(0, isqrt(n//3)+1, 4):
            y = isqrt(n-3*z*z)
            if y*y + 3*z*z == n:
                triples.add((x, y if (y-3*x) % 8 == 0 else -y, z))
    return triples


def norm_counts(last):
    checked = 0
    for m, triples in three_tree(last):
        if m <= 9:
            distinct = set(map(tuple, triples))
            assert len(distinct) == len(triples) and distinct == literal_three(m)
        x, y, z = triples.T
        a, b, c = points(m)
        assert np.count_nonzero(z == 0) == np.count_nonzero(c == 0) == 1
        assert np.array_equal(x[z == 0], a[c == 0])
        assert np.array_equal(y[z == 0], b[c == 0])
        axis = abs(int(x[z == 0][0]))
        assert axis % 3 != 0
        power = 1 << (2*m+3)
        size = isqrt(power//7)+1
        eisenstein = np.bincount(abs(x[z != 0]), minlength=size) % 2
        gaussian = np.bincount(abs(a[c != 0]), minlength=size) % 2
        expected = np.zeros(size, dtype=int)
        for label in range(3, size, 6):
            expected[label] = odd_pairs(power-7*label*label)
        expected[axis] = m % 4 in (0, 1)
        assert np.array_equal(gaussian ^ eisenstein, expected)
        checked += size//2
    print("Depths, odd labels checked", last, checked)


def rotation_checks():
    comparisons = 0
    for h in range(2, 8):
        d = 1 << h
        modulus = 4*d
        delta = root(h+5)
        alpha = (delta-1)//2 % modulus
        gamma = -(3+delta)//2 % modulus
        assert alpha*alpha % modulus == gamma
        powers = np.array([pow(5, i, modulus) for i in range(d)])
        atom, = np.flatnonzero(powers == alpha)
        normalized = {}
        for m, row in histograms(d, d+9):
            scale = -pow(delta, -1, modulus)*pow(gamma, m, modulus) % modulus
            normalized[m] = row[powers*scale % modulus//4]
        for k in (2, 4, 6, 8):
            for m in range(max(3, min(normalized)), d+2):
                diff = normalized[m+k] ^ normalized[m]
                if k % 4 == 2:
                    diff[atom] ^= 1
                indices = np.flatnonzero(transform(diff))
                assert (indices[0] if len(indices) else d) == min(d, m)
                if m >= d-1:
                    assert np.all(diff == (m == d-1))
                comparisons += d
        print("Width, log of atom", d, int(atom))
    print("Column comparisons", comparisons)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    norm_counts(17)
    rotation_checks()
    print("CPU seconds", round(process_time()-start, 3))
