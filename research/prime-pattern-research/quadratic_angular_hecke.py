"""Exact angular coordinates in characteristic two, with horizontal Hecke controls."""

from collections import Counter
from functools import cache
from math import gcd, isqrt
from time import process_time

from primitive import multiply
from quadratic_class_product import mul, norm_cases, split_prime
from quadratic_line_orbits import conjugate, line
from quadratic_line_theta import submasks, transfer
from quadratic_linear import projective_directions
from quadratic_theta_block import theta


ZERO = (0, 0)


def add(left, right):
    return left[0] ^ right[0], left[1] ^ right[1]


def ring_mul(left, right, mask):
    a, b = left
    c, d = right
    bd = multiply(b, d)
    return ((multiply(a, c) ^ bd) & mask,
            (multiply(a, d) ^ multiply(b, c) ^ (bd << 1)) & mask)


@cache
def angle_table(order):
    """Group order 4R, with even slopes modulo 8R and U-degree through R."""
    assert order and order & (order-1) == 0
    width = 8*order
    mask = (1 << (order+1))-1
    slope = 0
    constant, linear = 1, 0
    values = {}
    for j in range(4*order):
        assert slope not in values
        values[slope] = constant, linear
        slope = (slope+2)*pow(1-2*slope, -1, width) % width
        constant, linear = linear, constant ^ ((linear << 1) & mask)
    assert (slope, constant, linear) == (0, 1, 0)
    return values


def angle_checks():
    checked = 0
    for power in range(10):
        order = 1 << power
        table = angle_table(order)
        for t, value in table.items():
            paired = add(value, table[-t % (8*order)])
            assert not paired[1]
            assert paired[0] >> order == int(t % (4*order) == 2*order)
            if t and t != 4*order:
                degree = (paired[0] & -paired[0]).bit_length()-1
                assert (t & -t) == 2*degree
            checked += 1
    print("All angular classes", checked)


@cache
def directions(odd):
    return tuple(g for g in projective_directions(odd) if gcd(g[0]**2+g[1]**2, odd) == 1)


def horizontal(limit, order):
    table = angle_table(order)
    width = 8*order
    for x in range(1, isqrt(limit)+1, 2):
        inverse = pow(x, -1, width)
        extent = isqrt(limit-x*x)//2*2
        for y in range(-extent, extent+1, 2):
            yield x, y, x*x+y*y, table[y*inverse % width]


def rows(odd, limit, order, counts):
    result = {g: {} for g in directions(odd)}
    for x, y, norm, value in horizontal(limit, order):
        counts["row scans"] += 1
        for (a, b), polynomial in result.items():
            if (x*b-y*a) % odd:
                continue
            counts["memberships"] += 1
            polynomial[norm] = add(polynomial.get(norm, ZERO), value)
    return result


def transpose(values, order):
    """Turn each U coefficient into a bitset of q coefficients."""
    result = [0]*(order+1)
    for n, powers in values:
        while powers:
            bit = powers & -powers
            result[bit.bit_length()-1] |= 1 << n
            powers ^= bit
    return result


def moments(polynomial, order):
    return tuple(transpose(((n, v[j]) for n, v in polynomial.items()), order) for j in range(2))


def doubled(value, limit):
    low = value & ((1 << (limit//2+1))-1)
    return multiply(low, low)


def weighted(table, odd, order, limit, counts, only_top=False):
    """Apply inversion pairing before multiplying q and q² operands."""
    answer = [0]*(order+1)
    mask = (1 << (limit+1))-1
    for g, polynomial in table.items():
        inverse = conjugate(g, odd)
        if inverse < g:
            continue
        direct, linear = moments(polynomial, order)
        if inverse == g:
            assert not any(linear)
            products = [(direct, direct, 0)]
            counts["fixed directions"] += 1
        else:
            products = [(direct, linear, 1), (linear, direct, 1)]
            counts["inverse pairs"] += 1
        for left, right, shift in products:
            for j, value in enumerate(right):
                if not value or j+shift > order:
                    continue
                square = doubled(value, limit)
                stop = order-j-shift
                for i in range(stop if only_top else 0, stop+1):
                    if left[i] and square:
                        answer[i+j+shift] ^= multiply(left[i], square) & mask
                        counts["q products"] += 1
    return answer


def recover():
    start = process_time()
    counts = Counter()
    cases = list(norm_cases())
    levels = {spacing*s//2 for _, spacing, slots in cases for s in slots}
    answers = {}
    for level in sorted(levels):
        binary = level & -level
        odd, order = level//binary, binary//2
        table = rows(odd, 1023, order, counts)
        answers[level] = weighted(table, odd, order, 1023, counts, only_top=True)[order]
    built = process_time()
    recovered = {}
    for a, spacing, slots in cases:
        for s in reversed(slots):
            value = (answers[spacing*s//2] >> a) & 1
            for t in range(3*s, slots.stop, 2*s):
                value ^= recovered[a, spacing, t]
                counts["label XORs"] += 1
            recovered[a, spacing, s] = value
    finished = process_time()
    for (a, spacing, s), value in recovered.items():
        assert value == len(theta(a*a-2*(spacing*s)**2)) % 2
    assert len(recovered) == 526 and sum(recovered.values()) == 209
    print("Blocks, levels, slots, odd", len(cases), len(levels), len(recovered), sum(recovered.values()))
    print("Build and product, recovery, reference CPU", built-start, finished-built,
          process_time()-finished, dict(counts))


def row_checks():
    start = process_time()
    order, limit = 16, 2047
    mask = (1 << (order+1))-1
    counts = Counter()
    levels = (1, 3, 5, 7, 9, 15, 17, 21, 23, 25)
    tables = {odd: rows(odd, limit, order, counts) for odd in levels}
    for odd, table in tables.items():
        for p in (3, 5, 7, 13, 17):
            for g, series in table.items():
                if odd % p == 0:
                    parent = tables[odd//p][line(*g, odd//p)]
                elif p % 4 == 1:
                    x, y = split_prime(p)
                    terms = []
                    for sign in (1, -1):
                        source = line(*mul(g, (x, -sign*y)), odd)
                        slope = sign*y*pow(x, -1, 8*order) % (8*order)
                        terms.append((tables[odd][source], angle_table(order)[slope]))
                for n in range(1, limit//p+1):
                    up = series.get(n*p, ZERO)
                    vp = series.get(n//p, ZERO) if n % p == 0 else ZERO
                    actual = add(up, vp)
                    if odd % p == 0:
                        assert up == (parent.get(n//p, ZERO) if n % p == 0 else ZERO)
                        counts["level prime"] += 1
                    elif p % 4 == 3:
                        assert actual == ZERO
                        counts["inert"] += 1
                    else:
                        expected = ZERO
                        for source, unit in terms:
                            expected = add(expected, ring_mul(source.get(n, ZERO), unit, mask))
                        assert actual == expected
                        counts["split"] += 1
                    if p == 5:
                        no_shift = ring_mul(series.get(n, ZERO), (2, 0), mask)
                        counts["false scalar" if odd > 1 else "scalar errors"] += actual != no_shift
    assert not counts["scalar errors"] and counts["false scalar"]
    print("Row Hecke CPU", process_time()-start, dict(counts))


def section(series, p, limit):
    return sum(((series >> (p*n)) & 1) << n for n in range(1, limit//p+1))


def weighted_checks():
    start = process_time()
    order, limit = 8, 2047
    counts = Counter()
    tables = {}
    for odd in (1, 3, 5, 7, 9, 17, 25, 49, 289):
        table = rows(odd, limit, order, counts)
        tables[odd] = weighted(table, odd, order, limit, counts)
    for p in (3, 5, 7, 17):
        for odd in (p, p*p):
            mismatches = 0
            nonempty = 0
            for j, series in enumerate(tables[odd]):
                actual = section(series, p, limit)
                target = 0
                if odd == p*p:
                    parent = tables[p][j]
                    target = sum(((parent >> n) & 1) << (p*n) for n in range(1, limit//(p*p)+1))
                mismatches += (actual ^ target).bit_count()
                nonempty += actual.bit_count()
                counts["weighted checks"] += limit//p
            if p % 8 in (5, 7):
                assert not mismatches
            print("Weighted prime, level, nonzero, mismatches", p, odd, nonempty, mismatches)
    print("Weighted CPU", process_time()-start, dict(counts))


def trace_powers(terms):
    """The older trace uses e, with x=y=Delta^5 and e=Delta+Delta^4."""
    result = 0
    for a, b, c in terms:
        for j in submasks(c):
            result ^= 1 << (5*(a+b)+c+3*j)
    return result


def apply_columns(columns, polynomial):
    result = 0
    while polynomial:
        bit = polynomial & -polynomial
        result ^= columns[bit.bit_length()-1]
        polynomial ^= bit
    return result


def hecke_powers(powers, limit, polynomials):
    # Columns are T_3 applied to individual powers of Delta, in the Delta basis.
    columns = [0, 0, 0, 1 << 1]
    for j in range(4, 3*4**5+4):
        columns.append((columns[j-3] << 1) ^ (columns[j-4] << 4))
    output_mask = (1 << (limit//3+1))-1
    for j in range(1, 65):
        direct = section(powers[j], 3, limit)
        direct ^= sum(((powers[j] >> n) & 1) << (3*n) for n in range(1, limit//9+1))
        assert direct == apply_columns(powers, columns[j]) & output_mask
    for h in range(1, 6):
        columns = [apply_columns(columns, column) for column in columns]
        assert apply_columns(columns, polynomials[h]) == polynomials[h-1]
        width = 4**h
        assert all(columns[j] == 0 for j in range(1, 2*width, 2))
        failures = [j for j in range(1, width+4, 2)
                    if columns[2*width+j] != 1 << j]
        if h >= 2:
            assert failures == [width+3]
            assert columns[3*width+3] == (1 << (width+3)) ^ (1 << 3)
        print("Hecke depth, lowering, failed odd offsets", h, True, failures)


def scalar_checks():
    start = process_time()
    counts = Counter()
    limit, order = 4095, 32
    mask = (1 << (limit+1))-1
    table = rows(1, limit, order, counts)
    coefficients, remainder = moments(table[0, 0], order)
    assert not any(remainder)
    delta = sum(1 << (i*i) for i in range(1, isqrt(limit)+1, 2))
    assert coefficients[0] == delta
    for h in range(5):
        repeated = delta
        for _ in range(2*h+2):
            repeated = doubled(repeated, limit)
        assert coefficients[1 << h] == multiply(delta, repeated) & mask
    product = weighted(table, 1, order, limit, counts)
    seven = sum(1 << n for n in range(7, limit+1, 8))
    powers = [1]
    for i in range(1, limit+1):
        powers.append(multiply(powers[-1], delta) & mask)
    trace = {(1, 2, 8)}
    polynomials = []
    for h in range(6):
        value = product[1 << h] & seven
        terms = set()
        while value:
            lead = (value & -value).bit_length()-1
            terms.add(lead)
            value ^= powers[lead]
        polynomial = sum(1 << j for j in terms)
        polynomials.append(polynomial)
        if h < 2:
            assert terms == [{7}, {15}][h]
        else:
            assert polynomial == trace_powers(trace)
            if h < 5:
                trace = transfer(trace)
        assert max(terms) == (8*4**h+13)//3
        if h >= 2:
            shift = 2*4**h
            tail = polynomial ^ (polynomials[h-1] << shift)
            if h == 2:
                assert tail == 1 << 23 and 12*23 > 17*4**h
            else:
                assert 12*(tail.bit_length()-1) < 17*4**h
        print("Scalar h, Delta terms, minimum, maximum, top", h, len(terms),
              min(terms), max(terms), sorted(terms)[-6:])
    hecke_powers(powers, limit, polynomials)
    print("Scalar angular CPU", process_time()-start, dict(counts))


if __name__ == "__main__":
    recover()
    angle_checks()
    row_checks()
    weighted_checks()
    scalar_checks()

