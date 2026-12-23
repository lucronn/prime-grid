"""Compare prime pixels, integer triples and binary parity under the seven-grid rotation."""
from itertools import product
from math import isqrt
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_run_theta import odd_pairs
from grid_sphere_sections import transform
from grid_sphere_tree import viewer
from mersenne_grid_selection import LAST


def root(bits):
    """Lift the branch of sqrt(-7) congruent to 3 modulo 8."""
    assert bits >= 3
    delta = 3
    for level in range(3, bits):
        if (delta*delta+7) % (1 << (level+1)):
            delta += 1 << (level-1)
    assert (delta*delta+7) % (1 << bits) == 0 and delta % 8 == 3
    return delta


def rotation(d):
    """Return delta modulo 8d and gamma modulo 4d to allow for the division."""
    delta = root(d.bit_length()+4)
    return delta % (8*d), (-(3+delta)//2) % (4*d)


def points(m):
    """Produce oriented triples. The final coordinate is kept nonnegative."""
    previous = np.array([[1, -5, 0], [1, 3, 4]], np.int64)
    if m == 1:
        return previous.T
    current = np.array([[1, 11, 0], [-3, 7, 4], [-3, -1, 8]], np.int64)
    for _ in range(3, m+1):
        x, y, z = current.T
        direct = np.column_stack((-(3*x+y)//2, (7*x-3*y)//2, 2*z))
        a, b, c = previous.T
        plus = np.column_stack((-3*a-c, 7*a-3*c, 4*abs(b)))
        minus = np.column_stack((-3*a+c, 7*a+3*c, 4*abs(b)))
        previous, current = current, np.vstack((direct, plus, minus[c != 0]))
    x, y, z = current.T
    assert np.all((x % 4 == 1) & ((y-3*x) % 8 == 0) & (z % 4 == 0))
    assert np.all(7*x*x+y*y+z*z == 1 << (2*m+3))
    return x, y, z


def literal(m):
    """Independent enumeration from positive coordinates."""
    power = 1 << (2*m+3)
    result = set()
    for label in range(1, isqrt(power//7)+1, 2):
        x = label if label % 4 == 1 else -label
        n = power-7*x*x
        for z in range(0, isqrt(n)+1, 4):
            y = isqrt(n-z*z)
            if y*y+z*z == n:
                result.add((x, y if (y-3*x) % 8 == 0 else -y, z))
    return result


def bins(labels, d):
    return np.bincount((labels-1)//4 % d, minlength=d)


def scan(m):
    e = 2*m+3
    x, y, z = points(m)
    if m <= 8:
        direct = literal(m)
        assert len(x) == len(direct) and set(zip(x, y, z, strict=True)) == direct
    labels = np.arange(3, isqrt((1 << e)//7)+1, 6)
    values = (1 << e)-7*labels**2
    marks = np.array([odd_pairs(int(n)) for n in values], bool)
    primes = np.array([bool(fmpz(int(n)).is_prime()) for n in values], bool)
    counts = np.bincount(abs(x), minlength=isqrt((1 << e)//7)+1)
    assert np.array_equal(marks, counts[labels] % 2)
    unique = (x % 3 == 0) & (counts[abs(x)] == 1) & (np.gcd(y, z) == 1)
    assert np.array_equal(np.sort(abs(x[unique])), labels[primes])
    if e <= 29 and len(labels):
        visible = values <= LAST
        flags = viewer(e, labels[visible], 7)
        assert np.array_equal(flags, primes[visible])
        print("e, visible, odd, prime", e, int(visible.sum()), int(marks[visible].sum()), int(flags.sum()))
    return np.where(labels % 4 == 1, labels, -labels), marks, primes


def colors():
    """Track signed z rather than absolute z, selecting z=1 modulo 3 at the end."""
    residues = [v for v in product(range(3), repeat=3) if v.count(0) == 1]

    def index(x, y, z):
        return residues.index((x % 3, y % 3, z % 3))

    permutations = []
    for sign in (0, 1, -1):
        permutation = np.zeros(1 << len(residues), np.uint16)
        for i, (x, y, z) in enumerate(residues):
            j = index(y, -x, -z) if sign == 0 else index(-z, x, sign*y)
            bit = 1 << i
            permutation[bit:2*bit] = permutation[:bit] | (1 << j)
        permutations.append(permutation)
    read = np.zeros(1 << len(residues), np.uint16)
    for y in (1, 2):
        read ^= (np.arange(len(read), dtype=np.uint16) >> index(0, y, 1)) & 1
    return index, permutations, read


def histograms(d, last):
    """Fold the tree once e-2 is large enough that the norm term vanishes modulo 4d."""
    modulus = 4*d
    delta, gamma = rotation(d)
    index, permutations, read = colors()
    first = max(1, (modulus.bit_length()-1)//2)

    def seed(m):
        state = np.zeros(d*d, np.uint16)
        for x, y, z in zip(*points(m), strict=True):
            u = (y+delta*x)//2 % modulus
            for signed in ((z, -z) if z else (0,)):
                state[(u//4)*d+signed//4 % d] ^= 1 << index(x, y, signed)
        return state

    cells = np.arange(d*d)
    u, t = 4*(cells//d)+3, cells % d
    inverse = np.array([pow(4*i+3, -1, modulus) for i in range(d)])
    v = -4*t*t*inverse[cells//d] % modulus
    y = (u+v) % modulus
    x = (u-v)*pow(delta, -1, modulus) % modulus
    assert np.all(x % 4 == 1)
    direct = (gamma*u % modulus//4)*d + 2*t % d
    jump = (gamma*(u-v+4*t) % modulus//4)*d
    destinations = (direct, jump + y % d, jump + (-y) % d)
    previous, current = seed(first), seed(first+1)
    for m in range(first, last+1):
        mask = read[previous] != 0
        yield m, bins(x[mask], d) % 2
        new = np.zeros_like(current)
        for destination, permute, state in zip(destinations, permutations, (current, previous, previous), strict=True):
            np.bitwise_xor.at(new, destination, permute[state])
        previous, current = current, new


def check():
    controls = {}
    for m in range(1, 17):
        labels, marks, primes = scan(m)
        controls[m] = labels[marks]
        if m in (7, 8, 11, 12):
            print("Eight bins, marks / primes", 2*m+3,
                  bins(labels[marks], 8).tolist(), bins(labels[primes], 8).tolist())
    checked = 0
    for h in range(2, 8):
        d = 1 << h
        delta, gamma = rotation(d)
        rows = dict(histograms(d, 2*d+12))
        logs = np.array([(-pow(5, i, 4*d)*pow(delta, -1, 4*d)) % (4*d)//4 for i in range(d)])
        for m in controls:
            expected = bins(controls[m], d) % 2
            if m in rows:
                assert np.array_equal(rows[m], expected)
            rows[m] = expected
        for jump in (4, 8, d):
            mapping = ((1+4*np.arange(d))*pow(gamma, jump, 4*d) % (4*d))//4
            if jump == d:
                assert np.array_equal(mapping, np.arange(d))
            for m in range(3, 2*d+13-jump):
                difference = rows[m+jump][mapping] ^ rows[m]
                support = np.flatnonzero(transform(difference[logs]))
                assert (support[0] if len(support) else d) == min(m, d)
                if m >= d-1:
                    assert np.all(difference == (m == d-1))
                checked += d
    print("Checked entries across rotation and moment comparisons", checked)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    check()
    print("CPU seconds", round(process_time()-start, 3))
