"""One integral auxiliary polynomial per low x class, common to every grid shift."""

from collections import Counter, defaultdict
from itertools import product
from math import comb, gcd, isqrt, prod
from random import Random

from flint import fmpz_mat, fmpz_poly

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle import addresses
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclerow import simple_roots
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonpatch import odd_root
from root_scale_lattice import exact


def bound(k, b, degree, cap_d, cap_h, precision, bits_d, bits_h, gap):
    """Log2 of an upper bound on the index and four times the LLL margin."""
    width = (cap_d+1)*(cap_h+1)
    rank = (2*degree+1)*width
    index = 0
    step_d, step_h = k-gap-1, 2*k+1
    for t in range(0, precision, b):
        for a in range(0, precision-t, step_d):
            for c in range(0, precision-t-a, step_h):
                ways = (1 if a else cap_d+1)*(1 if c else cap_h+1)
                index += ways*(precision-t-a-c)
    scale = k*degree*(degree+1)*width+rank*(bits_d*cap_d+bits_h*cap_h)//2
    penalty = rank*(rank-1+2*(rank-1).bit_length())
    return index, 4*(rank*precision-index-scale)-penalty


def physical():
    k = 166096404
    for degree, i, j, b, q in ((2, 11, 1, 110081097, 440324388),
                                (2, 15, 2, 106199457, 424797828),
                                (2, 24, 3, 103841347, 415365388),
                                (3, 38, 8, 99754474, 598526844)):
        rank = (2*degree+1)*(i+1)*(j+1)
        index, margin = bound(k, b, degree, i, j, q, 4068, 2472, 2047)
        _, previous = bound(k, b-1, degree, i, j, q-2*degree, 4068, 2472, 2047)
        assert margin > 0 >= previous and q == 2*degree*b
        print("degree, rank, b, q, index, scaled margin", degree, rank, b, q, index, margin)


def times(left, right, modulus):
    """Truncated arithmetic on t, D and H, with all coefficients reduced."""
    out = Counter()
    for (i, j, k), a in left.items():
        for (u, v, w), b in right.items():
            out[i+u, j+v, k+w] += a*b
    return {key: value % modulus for key, value in out.items() if value % modulus}


def root_series(base, x0, b, shared, period, p, q):
    modulus = 1 << q
    constant = base-4*x0*x0
    root = odd_root(constant*pow(3, -1, 2*modulus) % (2*modulus), 1, q)
    inv = pow(constant, -1, modulus)
    mask_inv = pow(p*constant, -1, modulus)
    stride = 1 << b
    change = {(1, 0, 0): -2*x0*stride*inv, (2, 0, 0): -stride**2*inv,
              (0, 1, 0): -(shared//4)*mask_inv, (0, 0, 1): period//4*mask_inv}
    one = (0, 0, 0)
    expansion = Counter({one: root})
    power = {one: 1}
    level = 0
    while power:
        power = times(power, change, modulus)
        catalan = comb(2*level, level)//(level+1)
        for key, value in power.items():
            expansion[key] += 2*(-1)**level*catalan*root*value
        level += 1
    result = {key: value % modulus for key, value in expansion.items() if value % modulus}
    squared = times(result, result, modulus)
    check = {one: root**2 % modulus}
    check.update({key: 4*root**2*value % modulus for key, value in change.items()})
    assert squared == {key: value for key, value in check.items() if value}
    return result


def constraints(base, x0, b, shared, period, p, q, degree, cap_d, cap_h, positive_only=False):
    modulus = 1 << q
    y = root_series(base, x0, b, shared, period, p, q)
    x = {(0, 0, 0): x0, (1, 0, 0): 1 << b}
    terms, columns = [], []
    power = {(0, 0, 0): 1}
    for j in range(degree+1):
        for v in range(1+int(j < degree)):
            if positive_only and not j+v:
                continue
            poly = times(power, y, modulus) if v else power
            for a, c in product(range(cap_d+1), range(cap_h+1)):
                terms.append((j, v, a, c))
                columns.append({(t, i+a, h+c): value for (t, i, h), value in poly.items()})
        power = times(power, x, modulus)
    rows = defaultdict(lambda: [0]*len(terms))
    for col, expansion in enumerate(columns):
        for key, value in expansion.items():
            if positive_only and not key[0]:
                continue
            rows[key][col] = value
    return terms, list(rows.values())


def relation(rows, weights, q, index_bound, *, nonzero_from=0):
    """Dualize the row Hermite form and reduce after the archimedean scaling."""
    modulus = 1 << q
    n = len(weights)
    diagonal = [[modulus*int(i == j) for j in range(n)] for i in range(n)]
    hermite = fmpz_mat(rows+diagonal).hnf().tolist()
    assert not any(any(row) for row in hermite[n:])
    triangular = [list(map(int, row)) for row in hermite[:n]]
    index = n*q
    for i, row in enumerate(triangular):
        assert row[i] > 0 and not any(row[:i]) and modulus % row[i] == 0
        index -= row[i].bit_length()-1
    assert index <= index_bound
    basis = []
    for target in diagonal:
        answer = [0]*n
        for i in reversed(range(n)):
            tail = sum(triangular[i][j]*answer[j] for j in range(i+1, n))
            answer[i] = exact(target[i]-tail, triangular[i][i])
        basis.append([a*w for a, w in zip(answer, weights)])
    reduced = fmpz_mat(basis).lll().tolist()
    selected = next(row for row in reduced if any(row[nonzero_from:]))
    vector = list(map(int, selected))
    height = sum(map(abs, vector))
    assert 0 < height < modulus
    result = [exact(a, w) for a, w in zip(vector, weights)]
    assert all(sum(c*x for c, x in zip(result, row)) % modulus == 0 for row in rows)
    return result, q-height.bit_length(), index_bound-index


def specialize(coefficients, low, high):
    """Take the first nonzero Taylor coefficient at the actual parameter pair."""
    max_order = max(a+c for _, _, a, c in coefficients)
    for total in range(max_order+1):
        for i in range(total+1):
            h = total-i
            values = Counter()
            for (j, v, a, c), value in coefficients.items():
                if a >= i and c >= h:
                    factor = comb(a, i)*comb(c, h)*low**(a-i)*high**(c-h)
                    values[j, v] += value*factor
            if any(values.values()):
                n = max(j for j, _ in values)
                poly = [fmpz_poly([values[j, v] for j in range(n+1)]) for v in (0, 1)]
                return total, poly
    raise AssertionError("Zero input polynomial")


def singular(coefficients, low, high):
    """Force multiplicity three at the tested fiber without changing its first live jet."""
    out = Counter()
    for (j, v, a, c), value in coefficients.items():
        for i, h in product(range(3), range(2)):
            out[j, v, a+i, c+h] += value*comb(2, i)*(-low)**(2-i)*(-high)**(1-h)
    return out


def intersections(poly, label, x0, b, degree, stats):
    a, c = poly
    eliminant = 3*a*a-fmpz_poly([label, 0, -4])*c*c
    assert eliminant and eliminant.degree() <= 2*degree
    result = []
    for candidate, _ in eliminant.roots():
        x = int(candidate)
        stats["roots"] += 1
        residual = label-4*x*x
        if x <= 0 or x % (1 << b) != x0 or residual <= 0:
            continue
        y = isqrt(residual//3)
        if 3*y*y != residual or y % 2 == 0:
            continue
        signed = y if y % 4 == 1 else -y
        if a(x)+signed*c(x) == 0:
            result.append((x, y, gcd(x, y) == 1))
    return sorted(result)


def brute(label, x0, k, b):
    found = []
    for x in range(x0, 1 << (k-1), 1 << b):
        residual = label-4*x*x
        if residual > 0:
            y = isqrt(residual//3)
            if 3*y*y == residual:
                found.append((x, y, gcd(x, y) == 1))
    return found


def words(records):
    full = clean = 0
    for slot, x, y, primitive in records:
        full ^= 1 << slot
        if primitive:
            clean ^= 1 << slot
    return full, clean


def panel(k, wheel):
    degree, cap_d, cap_h = 2, 2, 1
    d, b = k-4, k-9
    q = 3*b
    shared = 1 << (d+1)
    step = shared*wheel
    limit = 1 << (2*k)
    primes = (67, 71)
    p = prod(primes)
    highs, small, shifts = addresses(step, 8*limit, 64, primes, (1, 1))
    lows = [exact(value, shared) for value in small]
    bits_d, bits_h = lows[-1].bit_length(), highs[-1].bit_length()
    index, margin = bound(k, b, degree, cap_d, cap_h, q, bits_d, bits_h, k-d)
    assert margin > 0, (k, bits_d, bits_h, margin)
    stats = Counter()
    rng = Random(104*k+wheel)
    for target in (1, 3):
        while True:
            x = rng.randrange(4 << (k-4), 5 << (k-4), 2)+1
            if x % 3 == 0:
                continue
            square = ((1 << d)-1-4*x*x)*pow(3, -1, shared) % shared
            roots = simple_roots(1, 0, -square, d+1)
            y = rng.choice(roots) % (1 << d)+(rng.randrange(4) << d)
            if (gcd(x, y) == 1) == (target == 1):
                break
        base = 4*x*x+3*y*y-step*shifts[target]
        assert 0 < base and base+step*shifts[-1] < limit and base % 24 == 7
        for offset in ((0, 2) if target == 1 else (0,)):
            x0 = (x+offset) % (1 << b)
            terms, rows = constraints(base, x0, b, shared, 8*limit, p, q, degree, cap_d, cap_h)
            weights = [1 << (k*(j+v)+bits_d*a+bits_h*c) for j, v, a, c in terms]
            coeff, spare, saved = relation(rows, weights, q, index)
            equation = dict(zip(terms, coeff))
            stats["reductions"] += 1
            stats["min spare"] = min(stats.get("min spare", q), spare)
            stats["min index saving"] = min(stats.get("min index saving", index), saved)
            records, oracle = [], []
            for slot, (low, high, shift) in enumerate(zip(lows, highs, shifts)):
                label = base+step*shift
                assert p*(label-base) == 8*limit*high-shared*low
                order, poly = specialize(equation, low, high)
                check_order, check = specialize(singular(equation, low, high), low, high)
                assert check_order == order+3 and check == poly
                stats["specializations"] += 1
                stats["singular controls"] += 1
                stats["live higher orders"] += order > 0
                actual = intersections(poly, label, x0, b, degree, stats)
                truth = brute(label, x0, k, b)
                assert actual == truth
                for u, v, primitive in truth:
                    signed = v if v % 4 == 1 else -v
                    stats["negative sign"] += signed < 0
                    for name, args in (("omit high", (low, 0)), ("omit low", (0, high))):
                        _, (a, c) = specialize(equation, *args)
                        stats[name] += a(u)+signed*c(u) != 0
                records.extend((slot, *row) for row in actual)
                oracle.extend((slot, *row) for row in truth)
            assert words(records) == words(oracle)
            assert offset or (target, x, y, target == 1) in records
            stats["records"] += len(records)
            stats["gcd rejects"] += sum(not point[-1] for point in records)
            stats["empty"] += not records
    print("k, wheel, rank, q, margin", k, wheel, len(terms), q, margin, dict(stats))
    return stats


if __name__ == "__main__":
    physical()
    total = Counter()
    for k in (256, 320):
        for wheel in (3, 105):
            total.update(panel(k, wheel))
    assert total["negative sign"] and total["gcd rejects"] and total["empty"]
    assert total["omit high"] or total["omit low"]
