"""Recover the centered constant after a single reduction of the nonconstant terms."""

from collections import Counter
from itertools import combinations
from math import comb, gcd, prod
from random import Random

from flint import fmpz_mat, fmpz_poly

from pell import floor_sum
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle import addresses
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclejets import constraints, intersections, relation, words
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclejoin import centered, lookup
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclerow import simple_roots
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonpatch import odd_root


def parameters(k, d, b, width, bits_d):
    assert b < d and 2*b > d+1 and 3*b <= 2*d-1
    rank = 4*width
    index = width*(6*b-1)+4*b-2*d
    weights = [1 << (k*degree+i*bits_d) for i in range(width) for degree in (1, 2, 1, 2)]
    cost = index+sum(w.bit_length()-1 for w in weights)
    margin = 4*(rank*4*b-cost)-rank*(rank-1+2*(rank-1).bit_length())
    return weights, index, margin


def physical():
    k = 166096404
    for width, b in ((2, 103811592), (4, 101506244), (8, 100538142), (91, 99804816)):
        d = k-2047
        rank = 4*width
        index = width*(6*b-1)+4*b-2*d
        scale = 6*k*width+8136*width*(width-1)
        margin = 4*(4*rank*b-index-scale)-rank*(rank-1+2*(rank-1).bit_length())
        assert margin > 4*rank*129 and 3*b < 2*d-1
        assert 4*b-2*k-129 < b-160
        print("width, rank, b, spare bits, high bits", width, rank, b,
              margin/(4*rank), k+449-(3*b-d))


def unit_root(label, x0, q):
    return odd_root((label-4*x0*x0)*pow(3, -1, 2 << q) % (2 << q), 1, q)


def rows_at(y, x0, d, b, p, width):
    """Columns within a block are x, x², y, xy. Only positive Taylor orders enter."""
    modulus = 1 << (4*b)
    inv = pow(3*y, -1, modulus)
    slope = -4*x0*inv % modulus
    curve = -(2*inv+3*slope*slope*inv//2) % modulus
    g = -3*slope*inv % modulus
    u = -(1 << d)*inv*pow(p, -1, modulus) % modulus
    other = g*g-3*curve*inv
    main = ((1, 2*x0, slope, y+x0*slope),
            (0, 1, curve, slope+x0*curve),
            (0, 0, curve*g, curve*(1+x0*g)))
    edge = ((0, 0, u*g, u*(1+x0*g)),
            (0, 0, u*other, u*(g+x0*other)),
            (0, 0, 0, 0))
    result = []
    for j in range(width+1):
        for power in range(3):
            row = [0]*(4*width)
            if j:
                row[4*j-4:4*j] = edge[power]
            if j < width:
                row[4*j:4*j+4] = main[power]
            row = [(c << ((power+1)*b)) % modulus for c in row]
            if any(row):
                result.append(row)
    return result


def pivot_basis(base, x0, d, b, p, width, weaken=False):
    """Generate integral columns in pivot order without computing a Hermite form."""
    modulus = 1 << (3*b)
    y = unit_root(base, x0, 3*b)
    slope = -4*x0*pow(3*y, -1, modulus) % modulus
    second = -2*base*pow(9*y**3, -1, modulus) % modulus
    g = 4*x0*pow(3*y*y, -1, modulus) % modulus
    u = -(1 << d)*pow(3*p*y, -1, modulus) % modulus
    z = second*pow(y, -1, modulus) % modulus
    basis = []
    for pivot in range(4*width):
        row = []
        prev_c = prev_linear = 0
        for i in range(width):
            last = i == width-1
            c_bits = 2*b-d-1-int(weaken) if last else 0
            delta_bits = 3*b-d if last else b-1
            c = int(pivot == 4*i) << c_bits
            delta = centered(-g*c, 1 << delta_bits)
            delta += int(pivot == 4*i+1) << delta_bits
            beta = centered(-second*c-slope*delta-u*(g*prev_linear-z*prev_c), 1 << (2*b))
            beta += int(pivot == 4*i+2) << (2*b)
            alpha = centered(-2*x0*beta-slope*c-y*delta-u*prev_linear, modulus)
            alpha += int(pivot == 4*i+3) << (3*b)
            row.extend((alpha, beta, c-x0*delta, delta))
            prev_c, prev_linear = c, delta+g*c
        basis.append(row)
    return basis


def basis_controls():
    rng = Random(104105)
    stats = Counter()
    order = ((1, 0), (2, 0), (0, 1), (1, 1))
    for d in range(10, 35):
        for b in range((d+1)//2+1, (2*d-1)//3+1):
            for width in (1, 2, 3):
                k = d+4
                base = (1 << d)*rng.randrange(1, 1 << (k+3), 2)-1
                x0 = rng.randrange(1, 1 << b, 2)
                p, q = 67*71, 4*b
                weights, index, _ = parameters(k, d, b, width, 14)
                terms, rows = constraints(base, x0, b, 2 << d, 8 << (2*k),
                                          p, q, 2, width-1, 0, positive_only=True)
                columns = [terms.index((j, v, i, 0)) for i in range(width) for j, v in order]
                matrix = fmpz_mat([[row[col] for col in columns] for row in rows])
                basis = pivot_basis(base, x0, d, b, p, width)
                assert abs(fmpz_mat(basis).det()) == 1 << index
                scaled = [[v*t for v, t in zip(row, weights)] for row in basis]
                assert abs(fmpz_mat(scaled).det()) == (1 << index)*prod(weights)
                assert not any(int(x) % (1 << q) for x in (matrix*fmpz_mat(basis).transpose()).entries())
                weak = pivot_basis(base, x0, d, b, p, width, weaken=True)[-4]
                assert any(int(x) % (1 << q) for x in (matrix*fmpz_mat([weak]).transpose()).entries())
                stats["bases"] += 1
                stats["threshold ties"] += 3*b == 2*d-1
                stats["vectors"] += len(basis)
                stats["weak failures"] += 1
    print("triangular controls", dict(stats))


def evaluate(coeff, low):
    """Return four specialized coefficients, using the first live derivative if needed."""
    width = len(coeff)//4
    for order in range(width):
        values = tuple(sum(coeff[4*j+a]*comb(j, order)*low**(j-order)
                           for j in range(order, width)) for a in range(4))
        if any(values):
            return values
    raise AssertionError("empty polynomial")


def residues(coeff, y, x0, k, d, p, modulus):
    """A short list of coefficients, including both the D² carry and high H."""
    inv = pow(3*p*y, -1, modulus)
    u = -(1 << d)*inv % modulus
    high = (1 << (2*k+2))*inv % modulus
    square = -(u*u//2)*pow(y, -1, modulus) % modulus
    out = Counter()
    for j in range(0, len(coeff), 4):
        a, b, c, e = coeff[j:j+4]
        i = j//4
        multiplier = c+e*x0
        out[i, 0] += x0*(a+b*x0)+multiplier*y
        out[i+1, 0] += multiplier*u
        out[i+2, 0] += multiplier*square
        out[i, 1] += multiplier*high
    return {key: value % modulus for key, value in out.items()}


def rounded(poly, low, high, modulus, height, bits_d, bits_h, tick_bits):
    guard = max(bits_d*i+bits_h*j for i, j in poly)
    ticks = 1 << tick_bits
    scale = ticks << guard
    residue = sum((c*scale//modulus)*low**i*high**j for (i, j), c in poly.items())
    bound = ((height*ticks+modulus-1)//modulus+len(poly)) << guard
    return abs(centered(residue, scale)) <= bound


def mask_phases(poly, lows, highs, modulus, tick_bits, stats):
    """Use only the coefficients of squarefree monomials of degree at most three."""
    n = len(lows)
    assert len(highs) == n and max(i+j for i, j in poly) <= 3
    bits_d = sum(lows).bit_length()
    bits_h = sum(highs).bit_length()
    guard = max(i*bits_d+j*bits_h for i, j in poly)
    ticks = 1 << tick_bits
    scale = ticks << guard
    gains = {key: (v % modulus)*scale//modulus for key, v in poly.items()}
    table = {}
    for count in range(4):
        for indices in combinations(range(n), count):
            mask = sum(1 << i for i in indices)
            d = sum(lows[i] for i in indices)
            h = sum(highs[i] for i in indices)
            value = sum(c*d**i*h**j for (i, j), c in gains.items())
            sub = mask
            while sub:
                sub = (sub-1) & mask
                value -= table[sub]
            table[mask] = value % scale
    error = len(gains)+len(table)
    short = {mask: value >> guard for mask, value in table.items()}

    def visit(k, coefficients):
        if not k:
            yield coefficients[0]
            return
        cut = 1 << (k-1)
        lower = {i: c for i, c in coefficients.items() if i < cut}
        yield from visit(k-1, lower)
        for i, c in coefficients.items():
            if i >= cut:
                lower[i-cut] = (lower[i-cut]+c) % ticks
                stats["short additions"] += 1
        yield from visit(k-1, lower)

    return visit(n, short), error


def mask_controls():
    rng = Random(8104)
    stats = Counter()
    modulus = 1 << 470
    ticks = 1 << 24
    for n in range(2, 11):
        lows = [rng.getrandbits(72) for _ in range(n)]
        highs = [rng.getrandbits(65) for _ in range(n)]
        lows[-1], highs[-1] = lows[0], highs[0]
        for target in (0, -1, 1, -(modulus >> 18), modulus >> 18):
            poly = {(i, j): rng.randrange(-modulus, modulus)
                    for i in range(4) for j in range(4-i)}
            x, y = sum(lows), sum(highs)
            poly[0, 0] += target-sum(c*x**i*y**j for (i, j), c in poly.items())
            before = stats["short additions"]
            phases, error = mask_phases(poly, lows, highs, modulus, 24, stats)
            for mask, phase in enumerate(phases):
                d = sum(c for i, c in enumerate(lows) if mask >> i & 1)
                h = sum(c for i, c in enumerate(highs) if mask >> i & 1)
                exact = sum(c*d**i*h**j for (i, j), c in poly.items()) % modulus
                assert (exact*ticks-phase*modulus) % (modulus*ticks) < error*modulus
                hit = abs(centered(exact, modulus)) <= modulus >> 18
                keep = abs(centered(phase, ticks)) <= (ticks >> 18)+error
                assert not hit or keep
                stats["phases"] += 1
                stats["true"] += hit
                stats["extra"] += keep and not hit
            assert mask == (1 << n)-1 and exact == target % modulus
            assert stats["short additions"]-before == 3*2**n-3-2*n-comb(n, 2)
    print("mask controls", dict(stats))


def high_check(label, base, wheel, x0, b, values, height, modulus, limit, last_shift, stats):
    """Compare all compatible high-anchor counts with a direct arithmetic progression."""
    a, t, c, e = values
    stride = wheel << (3*b+1)
    first = (-base)//stride+1
    last = (limit-1-base-last_shift)//stride
    count = last-first+1
    y = unit_root(label+first*stride, x0, 4*b)
    origin = x0*(a+t*x0)+(c+e*x0)*y
    delta = (c+e*x0)*(wheel << (3*b))*pow(3*y, -1, modulus) % modulus
    found = floor_sum(count, modulus, delta, origin+height)
    found -= floor_sum(count, modulus, delta, origin-height-1)
    expected = sum(abs(centered(origin+j*delta, modulus)) <= height for j in range(count))
    assert expected == found
    for j in {0, -first, count//2, count-1}:
        z = unit_root(label+(first+j)*stride, x0, 4*b)
        assert (origin+j*delta-x0*(a+t*x0)-(c+e*x0)*z) % modulus == 0
    stats["upper cases"] += count
    stats["upper accepted"] += found


def solve(k, d, b, wheel, primes, base, low_offsets, highs, shifts, x0, stats):
    p = prod(primes)
    step = wheel << (d+1)
    bits_d, bits_h = low_offsets[-1].bit_length(), highs[-1].bit_length()
    width = 2
    weights, index, margin = parameters(k, d, b, width, bits_d)
    assert margin > 4*len(weights)
    modulus = 1 << (4*b)
    y = unit_root(base, x0, 4*b)
    rows = rows_at(y, x0, d, b, p, width)
    assert rows == rows_at(unit_root(base, x0, 3*b), x0, d, b, p, width)
    coeff, spare, saving = relation(rows, weights, 4*b, index)
    assert not saving
    stats["reductions"] += 1
    stats["min spare"] = min(stats.get("min spare", spare), spare)
    height = sum(abs(c)*w for c, w in zip(coeff, weights))
    assert height < modulus//2
    poly = residues(coeff, y, x0, k, d, p, modulus)
    phases, error = mask_phases(poly, [low_offsets[1 << i] for i in range(len(primes))],
                                [highs[1 << i] for i in range(len(primes))], modulus, 16, stats)
    ticks = 1 << 16
    result = []
    for slot, (low, high, shift) in enumerate(zip(low_offsets, highs, shifts)):
        label = base+step*shift
        values = evaluate(coeff, low)
        a, t, c, e = values
        special = [0]*4+list(coeff)
        for i, v in enumerate(coeff):
            special[i] -= low*v
        assert evaluate(special, low) == values
        constant = centered(x0*(a+t*x0)+(c+e*x0)*unit_root(label, x0, 4*b), modulus)
        phase = sum(value*low**i*high**j for (i, j), value in poly.items())
        if any(coeff[i]+low*coeff[i+4] for i in range(4)):
            assert centered(phase, modulus) == constant
        else:
            assert phase % modulus == 0
        short = next(phases)
        assert (phase*ticks-short*modulus) % (modulus*ticks) < error*modulus
        keep = rounded(poly, low, high, modulus, height, bits_d, bits_h, 16)
        viable = abs(constant) <= height
        assert not viable or keep
        batch_keep = abs(centered(short, ticks)) <= (height*ticks+modulus-1)//modulus+error
        assert not viable or batch_keep
        stats["batch"] += batch_keep
        stats["slot tests"] += 1
        stats["rounded"] += keep
        stats["exact"] += viable
        high_check(label, base, wheel, x0, b, values, height, modulus,
                   1 << (2*k), step*shifts[-1], stats)
        if not viable:
            continue
        equation = fmpz_poly([-constant, a, t]), fmpz_poly([c, e])
        found = intersections(equation, label, x0, b, 2, stats)
        result.extend((slot, *row) for row in found)
        if found:
            no_high = sum(value*low**i for (i, j), value in poly.items() if not j)
            stats["wrong high"] += centered(no_high, modulus) != constant
            stats["wrong sign"] += sum(v % 4 == 3 for _, v, _ in found)
    return sorted(result)


def panel(k, wheel, primitive):
    d = k-4
    b = (2*d-1)//3
    r = (2*k+13)//3
    primes = (67, 71)
    shared = 1 << (d+1)
    limit = 1 << (2*k)
    step = shared*wheel
    highs, small, shifts = addresses(step, 8*limit, 64, primes, (1, 1))
    lows = [value//shared for value in small]
    rng = Random(105*k+wheel)
    stats = Counter()
    target = 3 if primitive else 1
    while True:
        x = rng.randrange(4 << (k-4), 5 << (k-4), 2)+1
        if not x % 3:
            continue
        value = ((1 << d)-1-4*x*x)*pow(3, -1, shared) % shared
        y = rng.choice(simple_roots(1, 0, -value, d+1)) % (1 << d)+(rng.randrange(4) << d)
        if (gcd(x, y) == 1) == primitive and (y % 4 == 3) == primitive:
            break
    base = 4*x*x+3*y*y-step*shifts[target]
    assert base % 24 == 7 and 0 < base and base+step*shifts[-1] < limit
    reference = Counter()
    for x0 in (x % (1 << b), (x+2) % (1 << b)):
        actual = solve(k, d, b, wheel, primes, base, lows, highs, shifts, x0, stats)
        oracle = []
        for prefix in range(x0, 1 << r, 1 << b):
            oracle.extend(lookup(k, d, r, base, step, primes, small, shifts, prefix, reference))
        assert actual == sorted(oracle) and words(actual) == words(oracle)
        stats["records"] += len(actual)
        stats["primitive"] += sum(row[-1] for row in actual)
        if x0 == x % (1 << b):
            assert (target, x, y, primitive) in actual
    print("k,b,r,wheel,old probes", k, b, r, wheel, reference["probes"], dict(stats))
    return stats


if __name__ == "__main__":
    physical()
    basis_controls()
    mask_controls()
    results = panel(384, 3, True)+panel(512, 105, False)
    assert results["wrong high"] and results["wrong sign"]
