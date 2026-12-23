"""Exact index, containment and planted controls for equations that move with a dyadic key."""

from collections import Counter, defaultdict
from math import comb, gcd, prod
from random import Random
from sys import argv

from flint import fmpz_mat, fmpz_poly

from pell import floor_sum
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle import addresses
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclecompact import (
    centered, evaluate, parameters, rows_at, solve, unit_root,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclejets import intersections, relation, root_series, times, words
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclerow import simple_roots


def log_index(rows, rank, q):
    """Index of the simultaneous kernel of the given rows modulo 2^q."""
    diagonal = [[int(i == j) << q for i in range(rank)] for j in range(rank)]
    matrix = fmpz_mat(rows+diagonal).hnf()
    pivots = [int(matrix[i, i]) for i in range(rank)]
    assert all(v > 0 and not v & (v-1) for v in pivots)
    return q*rank-sum(v.bit_length()-1 for v in pivots)


def distance_controls():
    rng = Random(105002)
    stats = Counter()
    for b, d in ((7, 11), (9, 14), (12, 21), (15, 23), (19, 30), (23, 37)):
        mu = 2*b-d-1
        base = (rng.randrange(1, 1 << (d+3), 2) << d)-1
        origin = rng.randrange(1, 1 << b, 2)
        for width in (1, 2, 3):
            def rows(x):
                return rows_at(unit_root(base, x, 4*b), x, d, b, 67*71, width)

            first = rows(origin)
            initial = width*(6*b-1)+4*b-2*d
            assert log_index(first, 4*width, 4*b) == initial
            for distance in range(b):
                second = origin+(rng.randrange(1, 16, 2) << (b-distance))
                increase = log_index(first+rows(second), 4*width, 4*b)-initial
                ordinary = max(0, 4*distance-2)
                last = max(0, 2*distance-2, 4*distance-2*mu-4)
                assert increase == (width-1)*ordinary+last, (b, d, width, distance, increase)
                stats["pairs"] += 1
                stats["same key"] += not distance
                stats["nearest rank eight"] += width == 2 and distance == 1
    print("two-center controls", dict(stats))


def moving_index(b, d, a, degree):
    assert 1 <= a and 3*a <= 2*b-d-1 and 5*a <= b
    assert 2*a <= d-b-1 and 3*b <= 2*d-1
    extra = 8*a-6 if degree == 0 else 11*a-7
    if degree >= 2:
        extra += max(0, a-3)
    return (degree+1)*(16*b-2*d-2)+extra


def expansions(base, origin, k, d, r, p, q):
    """Taylor coefficients in V,D,H before the substitution V = U + 2^a t."""
    modulus = 1 << q
    y = root_series(base, origin, r, 2 << d, 8 << (2*k), p, q)
    x = {(0, 0, 0): origin, (1, 0, 0): 1 << r}
    columns = (x, times(x, x, modulus), y, times(x, y, modulus))
    return [{(j, i+shift, h): v for (j, i, h), v in col.items()}
            for shift in (0, 1) for col in columns]


def moving_rows(columns, a, degree, q):
    rank = 8*(degree+1)
    matrix = defaultdict(lambda: [0]*rank)
    for e in range(degree+1):
        for i, col in enumerate(columns):
            for (j, mask, high), value in col.items():
                assert j <= 4
                for s in range(1, j+1):
                    row = matrix[e+j-s, s, mask, high]
                    row[8*e+i] = (value*comb(j, s) << (a*s)) % (1 << q)
    return {key: row for key, row in matrix.items() if any(row)}


def with_projection(rows, coarse, degree, q, a, division):
    """Add the demands F_n / 2^division integral and in the coarse kernel."""
    extra = [[0]*(8*degree)+[v << (4*a-division) for v in row] for row in coarse]
    if division:
        for j in range(8):
            row = [0]*(8*degree+8)
            row[8*degree+j] = 1 << (q-division)
            extra.append(row)
    return rows+extra


def sharp_division(a, degree):
    if degree == 0:
        return 3*a-3
    if degree == 1:
        return min(3*a-3, 2*a)
    cap = min(a, 2+max(0, a-3), 3*a-3)
    return cap if degree == 2 else min(3, cap)


def index_controls():
    stats = Counter()
    rng = Random(105003)
    p = 67*71
    for a in range(1, 7):
        for b, d in ((6*a+3, 9*a+5), (6*a+6, 9*a+10), (6*a+7, 9*a+13)):
            q, r = 4*b, b-a
            base = (rng.randrange(1, 1 << (d+3), 2) << d)-1
            origin = rng.randrange(1, 1 << r, 2)
            columns = expansions(base, origin, d+4, d, r, p, q)
            coarse = rows_at(unit_root(base, origin, 4*r), origin, d, r, p, 2)
            for degree in range(5):
                matrix = moving_rows(columns, a, degree, q)
                assert not any(h for _, _, _, h in matrix)
                rows = list(matrix.values())
                rank = 8*(degree+1)
                expected = moving_index(b, d, a, degree)
                actual = log_index(rows, rank, q)
                assert actual == expected, (a, b, d, degree, actual, expected)
                weak = [row for (_, _, mask, _), row in matrix.items() if mask < 2]
                assert log_index(weak, rank, q) < actual
                division = sharp_division(a, degree)
                stronger = with_projection(rows, coarse, degree, q, a, division+1)
                assert log_index(stronger, rank, q) > actual, (a, b, d, degree, division)
                stats["overdivision failures"] += 1
                combined = with_projection(rows, coarse, degree, q, a, division)
                assert log_index(combined, rank, q) == actual
                stats["indices"] += 1
                stats["inclusions"] += 1
                stats["terminal failures"] += 1
                stats["mu ties"] += 2*b-d-1 == 3*a
                stats["Taylor ties"] += 3*b == 2*d-1
    print("moving controls", dict(stats))


def phase_coefficients(columns, coeff, low, high, modulus):
    phases = [0]*6
    for i, value in enumerate(coeff):
        for (j, mask, h), c in columns[i % 8].items():
            phases[j+i//8] += value*c*low**mask*high**h
    return [v % modulus for v in phases]


def phase_at(coeff, low, label, x, q):
    alpha, beta, gamma, delta = [coeff[i]+low*coeff[i+4] for i in range(4)]
    return x*(alpha+beta*x)+(gamma+delta*x)*unit_root(label, x, q)


def compare_phases(columns, coeff, label, low, high, origin, b, a, height, stats):
    q, r = 4*b, b-a
    modulus, coarse = 1 << q, 1 << (q-2*a)
    phases = phase_coefficients(columns, coeff, low, high, modulus)
    intercept, slope = phases[0], sum(phases[1:])
    limit = 1 << a
    matches = limit
    if 2*height < coarse:
        matches = floor_sum(limit, coarse, slope, intercept+height)
        matches -= floor_sum(limit, coarse, slope, intercept-height-1)
    counted = 0
    for u in range(limit):
        x = origin+(u << r)
        child = [v+u*w for v, w in zip(coeff[:8], coeff[8:])]
        phase = sum(c*u**j for j, c in enumerate(phases))
        assert (phase-phase_at(child, low, label, x, q)) % modulus == 0
        assert (phase-phase_at(child, low, label, x+3*(1 << b), q)) % modulus == 0
        affine = intercept+slope*u
        assert (phase-affine) % coarse == 0
        keep = abs(centered(affine, coarse)) <= height
        exact = abs(centered(phase, modulus)) <= height
        assert keep or not exact
        counted += keep
        stats["children"] += 1
        stats["exact passes"] += exact
        stats["nonlinear"] += (phase-affine) % modulus != 0
    assert counted == matches
    stats["floor counts"] += 1
    stats["coarse passes"] += counted


def grouped(k, d, b, a, wheel, primes, base, lows, highs, shifts, origin, stats, force):
    q, r = 4*b, b-a
    columns = expansions(base, origin, k, d, r, prod(primes), q)
    rows = list(moving_rows(columns, a, 1, q).values())
    scale, _, _ = parameters(k, d, b, 2, lows[-1].bit_length())
    weights = scale+[v << a for v in scale]
    coeff, spare, saved = relation(rows, weights, q, moving_index(b, d, a, 1),
                                   nonzero_from=8 if force else 0)
    assert saved == 0
    if force:
        assert fmpz_mat([coeff[:8], coeff[8:]]).rank() == 2
    stats["min spare"] = min(stats.get("min spare", spare), spare)
    stats["reductions"] += 1
    height = sum(abs(c)*w for c, w in zip(coeff, weights))
    leading = int(any(coeff[8:]))
    division = sharp_division(a, leading)
    block = coeff[8*leading:8*leading+8]
    assert all(c % (1 << division) == 0 for c in block)
    projected = [c >> division for c in block]
    projected_height = sum(abs(c)*w for c, w in zip(projected, scale))
    assert projected_height <= height >> (division+a*leading)
    assert 2*projected_height < 1 << (4*r)
    stats["moving leading"] += leading
    result = []
    for slot, (low, high, shift) in enumerate(zip(lows, highs, shifts)):
        label = base+(wheel << (d+1))*shift
        assert prod(primes)*(label-base) == (8 << (2*k))*high-(2 << d)*low
        compare_phases(columns, coeff, label, low, high, origin, b, a, height, stats)
        alpha, beta, gamma, delta = evaluate(projected, low)
        y = unit_root(label, origin, 4*r)
        constant = centered(origin*(alpha+beta*origin)+(gamma+delta*origin)*y, 1 << (4*r))
        stats["projected phases"] += 1
        if abs(constant) <= projected_height:
            polynomial = fmpz_poly([-constant, alpha, beta]), fmpz_poly([gamma, delta])
            found = intersections(polynomial, label, origin, r, 2, stats)
            stats["quartics"] += 1
            result.extend((slot, *point) for point in found)
    return sorted(result)


def panel(k, a, wheel, primitive, force):
    d = k-4
    b = (2*d-1)//3
    r = b-a
    primes = (67, 71)
    shared = 2 << d
    limit, step = 1 << (2*k), shared*wheel
    highs, small, shifts = addresses(step, 8*limit, 64, primes, (1, 1))
    lows = [v//shared for v in small]
    rng = Random(105*k+wheel)
    target = 3 if primitive else 1
    while True:
        x = rng.randrange(4 << (k-4), 5 << (k-4), 2)+1
        if x % 3 == 0:
            continue
        value = ((1 << d)-1-4*x*x)*pow(3, -1, shared) % shared
        y = rng.choice(simple_roots(1, 0, -value, d+1)) % (1 << d)+(rng.randrange(4) << d)
        if (gcd(x, y) == 1) == primitive and (y % 4 == 3) == primitive:
            break
    base = 4*x*x+3*y*y-step*shifts[target]
    assert base % 24 == 7 and 0 < base and base+step*shifts[-1] < limit
    stats, oracle_stats = Counter(), Counter()
    for offset in (0, 2):
        origin = (x+offset) % (1 << r)
        actual = grouped(k, d, b, a, wheel, primes, base, lows, highs, shifts, origin, stats, force)
        oracle = []
        for u in range(1 << a):
            key = origin+(u << r)
            oracle.extend(solve(k, d, b, wheel, primes, base, lows, highs, shifts,
                                key, oracle_stats))
        assert actual == sorted(oracle) and words(actual) == words(oracle)
        if offset == 0:
            assert (target, x, y, primitive) in actual
        stats["records"] += len(actual)
        stats["primitive"] += sum(point[-1] for point in actual)
        stats["empty"] += not actual
    print("k, b, a, reference probes", k, b, a, oracle_stats["reductions"], dict(stats))
    return stats


if __name__ == "__main__":
    assert argv[1:] in ([], ["--force-moving"])
    force = bool(argv[1:])
    distance_controls()
    index_controls()
    totals = panel(384, 3, 3, True, force)+panel(512, 4, 105, False, force)
    assert totals["empty"] and totals["primitive"] and totals["records"] > totals["primitive"]

