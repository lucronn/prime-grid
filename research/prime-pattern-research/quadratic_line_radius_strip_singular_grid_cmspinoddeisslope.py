"""Project a full wheel word to one positive binary form and its dilation."""

from collections import Counter
from math import gcd, isqrt
from random import Random

from quadratic_line_radius_strip_singular_grid_cmspinoddeisbundle import small_grids
from quadratic_line_radius_strip_singular_grid_cmspinoddeiscircle import Circle48, ORDER, powers, raw_word
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheel import coefficients, factor


def binary_terms(slope, weight, limit):
    """Enumerate both parity layers modulo the global sign."""
    radiussq = 70*limit//(70*slope-99*weight)
    odd, even = Counter(), Counter()
    for a in range(isqrt(radiussq)+1):
        radius = isqrt(radiussq-a*a)
        for t in range(-radius if a else 1, radius+1):
            norm = slope*(a*a+t*t)+weight*(t*t+2*a*t-a*a)
            if norm <= limit:
                layer = odd if norm % 2 else even
                layer[norm] += 1
    return odd, even


def sublattice(top, scale):
    u = 4*(isqrt(scale)+1)+1
    modulus = u*u-2
    slope, weight = 2*(u*u+2)+4*u, u*u+2+4*u
    assert gcd(slope, weight) == 1 and slope*slope-2*weight*weight == 2*modulus**2
    assert 2*(70*slope-99*weight) > (5*70+99)*top
    limit = 2*(slope+5*weight)*top
    odd, _ = binary_terms(slope, weight, limit)
    diagonal = Counter()
    for v in range(isqrt(limit//2)+1):
        radius = isqrt(limit-2*v*v)
        lo = -radius if v else 1
        for z in range(lo+(u*v-lo) % modulus, radius+1, modulus):
            if z % 2:
                diagonal[z*z+2*v*v] += 1
    assert odd == diagonal
    print("Diagonal modulus, terms, distinct values", modulus, odd.total(), len(odd))


def diagonal_identity():
    bound = 12
    primitive = [(a, t) for a in range(bound+1) for t in range(-bound, bound+1)
                 if gcd(a, t) == 1 and (a or t > 0)]
    both = equal = 0
    for a, t in primitive:
        for c, d in primitive:
            det = a*d-c*t
            if not det:
                continue
            dot = a*c+t*d
            j = (t-a)*c+(a+t)*d
            z = (a+t)*c+(a-t)*d
            assert j*j-2*dot*dot+z*z == 2*det*det
            common = gcd(dot, j)
            assert common
            if j*j > 2*dot*dot:
                disc = (j*j-2*dot*dot)//common**2
                assert disc <= 2*det*det
                both += 1
                equal += disc == 2*det*det
    assert equal
    print("Primitive positive orthogonal pairs, equalities", both, equal)


def sparse_product(layer, wanted):
    by_value = sorted(layer.items())
    cutoff = max(wanted)
    observed = Counter()
    for second, copies in by_value:
        offset = 3*second
        if offset >= cutoff:
            break
        for first, multiplicity in by_value:
            value = offset+first
            if value > cutoff:
                break
            if value in wanted:
                observed[value] += copies*multiplicity
    return observed


def grid_targets(top, q, data):
    series = factor(top//2-1)
    table = {y: coefficients(series, y)[0] for y in range(top//4, top, 2) if y % 3}
    counts = {}
    tails = set()
    for index in range(576):
        (height, address), rows, _ = data(index)
        for j, row in enumerate(rows):
            y = 2*(height+1)+3*top//8*j
            for i in range(-2*q, 2*q):
                x = 4*address+1+top//q*i
                counts[y, x] = table[y][(x-1)//4]
            for lo, hi in row:
                for i in range(lo+4*q, hi+4*q):
                    x = 4*address+1+top//q*i
                    assert x*x >= 2*y*y
                    counts[y, x] = 0
                    tails.add((y, x))
    return counts, tails


def word(grids, data, product, field, power, top, q, slope):
    # Step rightwards by reversing the run of geometric coefficients.
    margin = top//q
    bound = slope*top+5*top
    cursor = 0
    endpoints = Counter()
    for index in grids:
        (height, address), rows, _ = data(index)
        for j, row in enumerate(rows):
            y = 2*(height+1)+3*top//8*j
            for lo, hi in sorted(row):
                for i in (lo, hi):
                    h = slope*y+4*address+1+margin*i-2
                    shift = bound-h-margin*(4*q-1)
                    assert shift >= 0
                    endpoints[shift] ^= power[cursor+i-lo]
                cursor += hi-lo
    value = 0
    for shift, weight in endpoints.items():
        for r in range(4*q):
            compressed = bound-shift-margin*r
            if product[2*(compressed+2)] % 2:
                value ^= field.mul(weight, power[4*q-1-r])
    return value


def check(k, s):
    top, q, scale = 7 << k, 1 << s, 8 << k
    reflected, data = small_grids(k, s)
    counts, tails = grid_targets(top, q, data)
    print("Heights, target points, tails", top, len(counts), len(tails))
    for slope in (scale, 2*scale, 4*scale):
        wanted = {2*(slope*y+x) for y, x in counts}
        odd, even = binary_terms(slope, 1, max(wanted))
        observed = sparse_product(odd, wanted)
        errors = Counter()
        for (y, x), count in counts.items():
            diff = observed[2*(slope*y+x)]-count
            assert diff >= 0
            if diff:
                errors["tail" if (y, x) in tails else "cone"] += 1
                errors["parity"] += diff % 2
        print("Slope, aliases", slope, dict(errors))
        if slope == 4*scale:
            assert not errors
            other = sparse_product(even, wanted)
            assert other
            print("Omitting odd selector, integer and parity errors", len(other),
                  sum(n % 2 for n in other.values()))
    field = Circle48()
    alpha = field.generator(ORDER)
    power = powers(field, alpha, 20*q)
    rng = Random(36127)
    words = 0
    for j in range(64):
        grids = [rng.randrange(576) for _ in range(1+j % 4)]
        result = word(grids, data, observed, field, power, top, q, 4*scale)
        expected = raw_word(grids, data, reflected, field, power, k, s, False)
        assert result == expected
        words += bool(result)
    print("Complete words, nonzero", 64, words)
    sublattice(top, scale)


if __name__ == "__main__":
    diagonal_identity()
    check(6, 2)
    check(7, 4)
