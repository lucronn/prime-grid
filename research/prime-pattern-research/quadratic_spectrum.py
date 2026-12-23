"""Local Fourier tables, affine contractions, and the planar boundary bounds."""

from collections import Counter
from itertools import product
from math import gcd, isqrt, log
from time import process_time

import numpy as np
from flint import nmod_mat, nmod_poly

from quadratic_arc_primes import density
from quadratic_gaussian import bilinear
from quadratic_reverse import norm


def components(p):
    """Rows computing reduction modulo each irreducible factor of x^4+1."""
    polynomial = nmod_poly([1, 0, 0, 0, 1], p)
    x = nmod_poly([0, 1], p)
    groups = []
    for factor, exponent in polynomial.factor()[1]:
        assert exponent == 1
        powers = [x**j % factor for j in range(4)]
        groups.append([[int(power[i]) for power in powers] for i in range(factor.degree())])
    return groups


def table(p, counts):
    groups = components(p)
    points = np.indices((p,)*4, dtype=np.int64).reshape(4, -1)
    a, b, c, d = points
    first = norm(points)
    second = bilinear(points)
    mask = (first**2-2*second**2) % p == 0
    support = np.zeros(p**4, dtype=np.int64)
    for index, group in enumerate(groups):
        active = np.any(np.array(group) @ points % p, axis=0)
        support += active.astype(np.int64) << index
    values = np.empty(p**4, dtype=np.int64)
    field = p**len(groups[0])
    for label in range(1 << len(groups)):
        active = label.bit_count()
        cells = support == label
        assert cells.sum() == (field-1)**active
        coefficient = (-1)**(active+1)*(field-1)**(len(groups)-active)
        if not active:
            coefficient = int(p**4*density(p))
        values[cells] = coefficient
        # Exact character sum at one representative of every support.
        phase = points[:, np.argmax(cells)] @ points[:, mask] % p
        histogram = np.bincount(phase, minlength=p)
        assert np.all(histogram[1:] == histogram[1])
        assert histogram[0]-histogram[1] == coefficient
        counts["exact supports"] += 1
    transformed = np.fft.fftn(mask.reshape((p,)*4)).ravel()
    assert np.max(abs(transformed-values)) < 1e-7
    assert np.all(values != 0) and abs(values).sum() <= 15*p**4
    assert np.array_equal(mask, support != (1 << len(groups))-1)
    degree = np.array([i.bit_count()*len(groups[0]) for i in range(1 << len(groups))])[support]
    singleton = degree == 1
    zero_norm = (first % p == 0) & (second % p == 0)
    reciprocal = (degree == 2) & ~zero_norm
    assert np.all(zero_norm[singleton])
    assert np.all(a[singleton] % p != 0)
    assert np.all((a*a+c*c)[singleton] % p == 0)
    assert np.all(second[reciprocal] % p != 0)
    assert np.all((first-2*(a*a+c*c))[reciprocal] % p == 0)
    assert np.all((second**2-2*(a*a+c*c)**2)[reciprocal] % p == 0)
    for label, selected in (("singleton", singleton), ("reciprocal", reciprocal),
                            ("other pair", (degree == 2) & zero_norm)):
        counts[label] += int(selected.sum())
    counts["Fourier coefficients"] += len(values)
    return groups, points, values


def affine_phase(p, equations, point):
    """Return the size and phase on a consistent affine space, zero for cancellation."""
    if not equations:
        return (p**4, 0) if not any(point) else (0, 0)
    echelon, rank = nmod_mat(equations, p).rref()
    remainder = list(point)
    phase = 0
    for row in echelon.tolist()[:rank]:
        leading = next(i for i, x in enumerate(row) if x)
        if leading == 4:
            return 0, 0
        step = remainder[leading]
        phase += step*int(row[-1])
        remainder = [(x-step*int(y)) % p for x, y in zip(remainder, row)]
    return (0, 0) if any(remainder) else (p**(4-rank), phase % p)


def grouped(p, groups, equations, point):
    """Character histogram, up to a constant, in units of 1/p^4."""
    hist = [0]*p
    for chosen in range(1, 1 << len(groups)):
        # Allow frequencies on the chosen components and zero the others.
        restrictions = [row+[0] for i, group in enumerate(groups) if not chosen >> i & 1
                        for row in group]
        size, phase = affine_phase(p, equations+restrictions, point)
        active = chosen.bit_count()
        hist[phase] += (-1)**(active+1)*size*p**(4-active*len(groups[0]))
    return [value-hist[-1] for value in hist]


def projection(p, groups, points, values, counts):
    queries = [[], [[1, 0, 0, 0, 1]], [[1, 0, -1, 0, 0], [0, 1, 0, 1, 2]],
               [[1, 2, 3, 4, 0], [1, 2, 3, 4, 1]],
               [[1, 0, 0, 1, 0], [0, 1, 1, 0, 0], [1, 1, 0, 0, 1]]]
    samples = [(0, 0, 0, 0), (1, 0, 0, 0), (1, 3, 2, 7),
               (-15, -29, -22, 39), (-15, 35, 10, 39)]
    for equations in queries:
        keep = np.ones(len(values), dtype=bool)
        for row in equations:
            keep &= (np.array(row[:4]) @ points-row[4]) % p == 0
        selected = points[:, keep]
        for point in samples:
            start = process_time()
            phase = np.array(point) @ selected % p
            direct = np.zeros(p, dtype=np.int64)
            np.add.at(direct, phase, values[keep])
            counts["direct CPU"] += process_time()-start
            start = process_time()
            compressed = grouped(p, groups, equations, point)
            counts["grouped CPU"] += process_time()-start
            assert compressed == list(direct-direct[-1])
            if not equations:
                hit = (norm(point)**2-2*bilinear(point)**2) % p == 0
                assert compressed == [int(hit)*p**4]+[0]*(p-1)
            counts["queries"] += 1
            counts["modes visited"] += int(keep.sum())
            counts["small systems"] += (1 << len(groups))-1


def local_checks():
    counts = Counter()
    tables = {}
    setup = process_time()
    for p in (3, 5, 7, 17):
        tables[p] = table(p, counts)
    print("Support and FFT checks, CPU", dict(counts), process_time()-setup)
    counts = Counter()
    for p, data in tables.items():
        projection(p, *data, counts)
    print("Affine queries", dict(counts))
    modulus = 15
    points = np.indices((modulus,)*4, dtype=np.int64).reshape(4, -1)
    target = (norm(points)**2-2*bilinear(points)**2) % modulus == 0
    actual = np.fft.fftn(target.reshape((modulus,)*4)).ravel()
    predicted = np.ones(modulus**4, dtype=np.int64)
    inactive = 0
    for p in (3, 5):
        reduced = points*pow(modulus//p, -1, p) % p
        index = np.ravel_multi_index(reduced, (p,)*4)
        predicted *= tables[p][2][index]
        inactive += int((index == 0).sum())
    assert np.max(abs(actual-predicted)) < 1e-7
    print("CRT frequencies and zero projections", len(predicted), inactive)


def planar_checks():
    counts = Counter()
    for m, size in product(range(1, 17), (1, 2, 4, 6)):
        reach = range(-size, size+1)
        vectors = list(product(reach, repeat=2))
        second = list(product(range(-2*size, 2*size+1), repeat=2))
        scales = [q for q in (1, 3, 5, 7, 15) if gcd(m, q) == 1]
        residue_counts = {q: Counter() for q in scales}
        area = {q: Counter() for q in scales}
        reciprocal = 0
        for x, y in vectors:
            points = [(z, w) for z, w in second if (x*z+y*w) % m == 0]
            common = gcd(x, y, m)
            if x or y:
                limit = min(size, isqrt(m//common))
                shortest = min(max(abs(z), abs(w)) for z, w in points if z or w)
                assert shortest <= limit
                reciprocal += 1/shortest
                counts["shortest lengths"] += 1
            for q in scales:
                local = Counter((a % q, b % q) for a, b in points)
                if x or y:
                    area[q][x % q, y % q] += common
                    upper = 1+12*size/(q*shortest)+32*size**2*common/(q*q*m)
                    assert max(local.values()) <= upper
                    counts["translated classes"] += len(local)
                for (a, b), amount in local.items():
                    residue_counts[q][x % q, y % q, a, b] += amount
        assert reciprocal <= 128*(1+log(m))**2*(size+size**2/m**0.5)
        for q in scales:
            area_limit = 8*size**2*(1+log(m))/q**2+4*size*m**0.5
            assert max(area[q].values()) <= area_limit
            full = size**4/(m*q**4)+size**3/(q*m**0.5)+size**2
            assert max(residue_counts[q].values()) <= 4096*(1+log(m))**2*full
            counts["first-row classes"] += len(area[q])
            counts["joint classes"] += len(residue_counts[q])
        counts["raw pairs"] += len(vectors)*len(second)
    print("Planar tests", dict(counts))


if __name__ == "__main__":
    local_checks()
    planar_checks()

