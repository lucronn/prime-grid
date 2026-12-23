"""Certified angular subdivisions on the two embeddings of a relative norm circle."""

from collections import Counter
from itertools import product
from math import isqrt
from time import process_time

from flint import arb, ctx, fmpz_mat

from quadratic_gaussian import bilinear
from quadratic_middle import (coefficient_lattice, complete, extensions, full_search,
                              planted, recover, residue, sufficient_bits)
from quadratic_reverse import norm


class Arc:
    """A closed arc of the t,u circle. Use the original coordinates for a full turn."""

    def __init__(self, alpha, sign, divisions, index):
        self.radical = sign*arb(2).sqrt()
        self.radius = 2*(alpha[0]+alpha[1]*self.radical).sqrt()
        self.sine, self.cosine = (arb(2*index)/divisions).sin_cos_pi()
        if divisions == 1:
            self.center = arb(0)
            self.tangent = self.inward = self.radius
        else:
            self.center = self.radius
            sine, cosine = (arb(1)/divisions).sin_cos_pi()
            self.tangent = self.radius*sine
            self.inward = self.radius*(1-cosine)

    def coordinates(self, point):
        a, b, c, d = point
        t = 2*a+(b-d)*self.radical
        u = 2*c+(b+d)*self.radical
        return self.center-self.cosine*t-self.sine*u, self.cosine*u-self.sine*t

    def contains(self, point):
        # Include uncertain endpoints on both sides. The solver deduplicates outputs.
        inward, _ = self.coordinates(point)
        return not (inward > self.inward)

    def translate(self, row):
        """Coefficients in 1,T,J,TJ,J² with J=center−radial and T tangent."""
        constant, u, t, ut, tt = (row[j]+self.radical*row[j+1] for j in range(0, 10, 2))
        s, c, center = self.sine, self.cosine, self.center
        normal, tangent = t*c+u*s, u*c-t*s
        radial2 = ut*s*c+tt*c*c
        mixed = ut*(c*c-s*s)-2*tt*c*s
        tangent2 = tt*s*s-ut*s*c
        # T² = radius² − (center−J)².
        difference = radial2-tangent2
        return (constant+normal*center+difference*center**2+tangent2*self.radius**2,
                tangent+mixed*center, -normal-2*center*difference, -mixed, difference)

    def weighted(self, row):
        a, b, c, d, e = self.translate(row)
        return (a, b*self.tangent, c*self.inward, d*self.tangent*self.inward,
                e*self.inward**2)

    def bound(self, row):
        return sum(abs(x) for x in self.weighted(row))


def certified(pair, row, q):
    return pair[0].bound(row)*pair[1].bound(row) < q**8


def propose(pair, basis, q, counts):
    """Rounding only proposes rows. Re-evaluate the exact row with enclosing balls."""
    matrix = []
    for row in basis.tolist():
        weighted = [x for arc in pair for x in arc.weighted(row)]
        matrix.append([(x*q**4).mid().floor().unique_fmpz() for x in weighted])
    scaled = fmpz_mat(matrix)
    counts["reductions"] += 1
    if not scaled.det():
        return None
    reduced, transform = scaled.lll(transform=True)
    assert transform*scaled == reduced and abs(transform.det()) == 1
    for values in (transform*basis).tolist():
        row = tuple(int(x) for x in values)
        counts["checked rows"] += 1
        if certified(pair, row, q):
            return row
    return None


def solve_cells(alpha, r, q, divisions, indices, share):
    """Use a prior certificate wherever both independent arc enclosures permit it."""
    counts = Counter()
    points = set()
    cache = {}
    arcs = {}
    unresolved = []
    start = process_time()
    basis = fmpz_mat(coefficient_lattice(r, alpha, q, 2))
    for cell in indices:
        pair = []
        for sign, total, index in zip((1, -1), divisions, cell):
            if (sign, index) not in arcs:
                arcs[sign, index] = Arc(alpha, sign, total, index)
            pair.append(arcs[sign, index])
        counts["cells"] += 1
        row = None
        if share:
            for previous in cache:
                counts["reuse checks"] += 1
                if certified(pair, previous, q):
                    row = previous
                    counts["reused"] += 1
                    break
        if row is None:
            row = propose(pair, basis, q, counts)
            if row is None:
                unresolved.append(cell)
                continue
            cache[row] = tuple(recover(list(row), 2, alpha, r, q, counts))
        hits = [x for x in cache[row] if all(arc.contains(x) for arc in pair)]
        counts["certified empty"] += not hits
        points.update(hits)
    counts["unresolved"] = len(unresolved)
    counts["points"] = len(points)
    return points, unresolved, counts, process_time()-start


def instance(k, missing):
    h, point = planted(k)
    alpha = norm(point), bilinear(point)
    radius = 2*(isqrt(2*alpha[0])+1)
    high = 1 << sufficient_bits((radius-1).bit_length(), 2)
    q = high >> missing
    return h, point, alpha, high, q, residue(point, q)


def full_grid(k):
    start = process_time()
    h, point, alpha, high, q, r = instance(k, 2)
    setup = process_time()-start
    counts = Counter()
    start = process_time()
    reference = full_search(extensions(r, q, h), h, alpha[0], [alpha[1]], counts)
    truth = set(reference[alpha[1]])
    assert point in truth
    print("Control k, bits, setup, full translations, hits, CPU", k, q.bit_length()-1,
          setup, counts["translations"], len(truth), process_time()-start)
    counts = Counter()
    start = process_time()
    old = set()
    for child in extensions(r, q, high):
        recovered = complete(child, high, alpha, 2, counts)
        assert recovered is not None
        old.update(recovered)
    assert old == truth
    print("Old prefix solves, CPU", counts["certified"], process_time()-start)
    with ctx.workprec(6*alpha[0].bit_length()+128):
        for divisions in ((1, 1), (4, 4), (16, 1), (1, 16)):
            for share in (False, True):
                if share and divisions == (1, 1):
                    continue
                indices = product(*(range(m) for m in divisions))
                found, missing, stats, seconds = solve_cells(alpha, r, q, divisions, indices, share)
                assert found <= truth
                for x in truth-found:
                    assert any(all(Arc(alpha, s, m, j).contains(x)
                                   for s, m, j in zip((1, -1), divisions, cell)) for cell in missing)
                if missing:
                    start = process_time()
                    result = full_search(extensions(r, q, h), h, alpha[0], [alpha[1]], stats)
                    found.update(result[alpha[1]])
                    seconds += process_time()-start
                assert found == truth
                print("Grid, reuse, counts and CPU", divisions, share, dict(stats), seconds)


def closest(point, sign, size):
    a, b, c, d = point
    radical = sign*arb(2).sqrt()
    angle = arb.atan2(2*c+(b+d)*radical, 2*a+(b-d)*radical)
    scaled = size*angle/(2*arb.pi())
    return int((scaled+arb(1)/2).floor().unique_fmpz()) % size


def narrow():
    start = process_time()
    h, point, alpha, high, q, r = instance(24, 6)
    assert q >= 8 << 24
    control = Counter()
    expected = complete(residue(point, high), high, alpha, 2, control)
    assert point in expected
    print("Narrow control prefix, setup + higher precision solve", q.bit_length()-1,
          process_time()-start)
    with ctx.workprec(6*alpha[0].bit_length()+128):
        for divisions in ((64, 64), (4096, 1), (1, 4096)):
            start = process_time()
            center = tuple(closest(point, s, m) for s, m in zip((1, -1), divisions))
            cells = [center]
            for axis, m in enumerate(divisions):
                if m > 1:
                    for step in (-1, 1):
                        neighbor = list(center)
                        neighbor[axis] = (center[axis]+step) % m
                        cells.append(tuple(neighbor))
            setup = process_time()-start
            points, unresolved, counts, elapsed = solve_cells(alpha, r, q, divisions, cells, True)
            assert points <= set(expected)
            assert center in unresolved or point in points
            print("Narrow sample only", divisions, center, dict(counts), "center certified",
                  center not in unresolved, "CPU with cell choice", elapsed+setup)


def coordinate_checks():
    counts = Counter()
    with ctx.workprec(256):
        for point in ((1, 0, 0, 0), (0, 0, -1, 0), (1, 0, 1, 0), (1, 0, -1, 0),
                      (-15, -29, -22, 39), (-15, 35, 10, 39)):
            alpha = norm(point), bilinear(point)
            for sign, m in product((1, -1), (1, 2, 4, 8, 16)):
                arcs = [Arc(alpha, sign, m, j) for j in range(m)]
                selected = [arc for arc in arcs if arc.contains(point)]
                assert 1 <= len(selected) <= 2
                counts["boundary doubles"] += len(selected) == 2
                a, b, c, d = point
                for arc in arcs:
                    inward, tangent = arc.coordinates(point)
                    t = 2*a+(b-d)*arc.radical
                    u = 2*c+(b+d)*arc.radical
                    for i in range(5):
                        row = [int(j == 2*i) for j in range(10)]
                        values = arc.translate(row)
                        terms = (1, tangent, inward, tangent*inward, inward**2)
                        actual = sum(x*y for x, y in zip(values, terms))
                        wanted = (1, u, t, u*t, t*t)[i]
                        assert (actual-wanted).contains(0)
                        if arc in selected:
                            assert not (abs(wanted) > arc.bound(row))
                        counts["basis comparisons"] += 1
    assert counts["boundary doubles"] > 0
    print("Arc coordinates", dict(counts))


if __name__ == "__main__":
    coordinate_checks()
    for size in (16, 24, 32):
        full_grid(size)
    narrow()

