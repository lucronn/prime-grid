"""Check a one-displacement binary row against direct norm parities."""

from collections import Counter
from cmath import exp, pi
from fractions import Fraction as F
from functools import reduce
from itertools import combinations
from math import comb, isqrt
from operator import xor

from prime_cache_edges import actual_points
from prime_cache_rank import binary_rank
from prime_cube_compact import EPS, density, marker_losses, prefix_data, primes_through
from primitive import divide, multiply
from theta_decode import Field, locator, powers, split_roots


N = 2**24
Q = N-1


def probability():
    for row in prefix_data(primes_through(2**20)):
        pass
    lo, hi = density(row)
    low = lo*(1-EPS)
    high = hi*(1+EPS)
    ordinary = marker_losses(N, row[0], hi)[0]
    # The slope is sampled by rounding on one specified numerator class.
    pool = 2**190*(F(2, 191)-F("1.25506")/190)/F(".694")
    assert pool > 2**182
    assert 2**190//(2**51*Q) >= 2**115
    assert 166096854+270 < 190*2**20
    assert 1+2*2**75*(1+190*F(".694")) < 2**84
    assert 3+191*F(".694") < 136
    assert 4+102*F(".694") < 75
    bias = 75*(136*F(2**20*2**84, 2**182)+F(1, 2**114))+F(8, 2**100)
    assert bias < F(1, 2**64)
    assert 2**29*2**25 < 2**(409-100)
    extension = 1+F(1, 2**16)
    local = 1+F(1, 2**20)
    pair = extension*high**2*local+(1+F(1, 2**15))*high/2**64
    credit = (3*N*low-2*comb(N, 2)*pair)/4
    floor = credit-2*high-ordinary-F(".002002")-F(1, 2**60)
    assert floor > F(".537")
    assert all(z*(4-z) <= 4*(1 <= z <= 3) for z in range(16))
    print("log2 grid pool lower, real bias upper", 182, float(bias))
    print("mu, pairs, credit, endpoints, ordinary, floor",
          *map(float, (N*low, comb(N, 2)*pair, credit, 2*high, ordinary, floor)))
    # Lower-tail cutoff on a positive tape. Require b >= 1/64 of its range.
    gate = F(1, 64)+F(1, 2**114)
    assert floor-gate > F(".52")
    print("gated floor", float(floor-gate))
    print("accepted bytes, short offset bits, projected slot seconds",
          (166096854+191+117+7)//8, row[1]+191+1, 17026668/N)
    wide = (1+F(1, 2**24))*local*high**2+17*high*(F(1, 2**300)+F(4097, 2**64))
    assert 2**24+1 < 4097**2
    assert 2**190//(2**32*Q) >= 2**134
    assert (N-1)*2**32 < 2**56
    print("wide full floor, relative pair charge",
          float(floor+comb(N, 2)*(pair-wide)/2), float(wide/high**2-1))
    optimize(low, wide, ordinary/N)


def monomial(index, modulus):
    value = 1
    for bit in bin(index)[2:]:
        value = divide(multiply(value, value) << int(bit), modulus)[1]
    return value


def boundary_columns(width, gap, modulus):
    leading = monomial(width, modulus)
    return [divide(x << j, modulus)[1] for x in (1, leading) for j in range(gap)]


def optimize(low, pair, extra):
    def score(width):
        return (3*width*low-width*(width-1)*pair)/4-width*extra-F(".002002")-F(1, 2**60)

    peak = (3*low+pair-4*extra)/(2*pair)
    field = Field(24)
    alpha = field.generator()
    modulus = check_polynomial(field, alpha)
    candidates = sorted(range(int(peak)-127, int(peak)+129), key=score, reverse=True)
    best = candidates[0]
    assert score(best-1) <= score(best) >= score(best+1)
    assert all(2**23 < width < Q for width in candidates)
    for width in candidates:
        rows = boundary_columns(width, 36, modulus)
        if binary_rank(rows) == 72:
            break
    else:
        raise AssertionError("no nonsingular boundary")
    # Independent encoding in three fields, without polynomial remainders.
    raw = []
    for i in (*range(36), *range(width, width+36)):
        raw.append(sum(field.power(alpha, i*j) << (24*k) for k, j in enumerate((1, 3, 5))))
    assert binary_rank(raw) == 72
    assert binary_rank(boundary_columns(N, 36, modulus)) == 37
    print("optimum, selected, scores and ranks", best, width, float(score(best)),
          float(score(width)), binary_rank(rows), binary_rank(boundary_columns(N, 36, modulus)))
    print("length savings, max fraction outside 36-shift, row slot seconds",
          N-width, float(F(36*16, N)), 17026668/width)
    print("full test years at two prices", *(float((width+1)*(499800593*F(".0066899224")
          +667408381*linear)/(365*86400)) for linear in (F(0), F(".001"))))


def boundary_checks():
    modulus = 0b10011
    width, gap = 7, 2
    assert binary_rank(boundary_columns(width, gap, modulus)) == 4
    words = Counter()
    outcomes = {}
    for tape in range(2**(width+gap)):
        first = divide(tape % 2**width, modulus)[1]
        second = divide(tape >> gap, modulus)[1]
        difference = first ^ divide(second << gap, modulus)[1]
        ends = (tape % 2**gap, tape >> width)
        assert outcomes.setdefault(difference, ends) == ends
        words[first, second] += 1
    assert len(outcomes) == 16 and set(words.values()) == {2}
    ranks = 0
    for width in (7, 10, 16):
        for k in range(1, width+2):
            responses = []
            for bit in range(width+k-1):
                response = 0
                for j in range(k):
                    if j <= bit < j+width:
                        response ^= monomial(bit-j, modulus) << (4*j)
                responses.append(response)
            assert binary_rank(responses) == 2*(k-1)+min(4, width-k+1)
            ranks += 1
    print("boundary tapes, end patterns, contiguous ranks", sum(words.values()), len(outcomes), ranks)


def weighted_controls():
    period, start, blur = 128, 16, 2
    cases = exact = missed = 0
    for length in (3, 5, 7):
        distribution = Counter()
        for r in (257, 263, 269, 271):
            slopes = [8*length*b//r for b in range(1, r, 7) if r < 8*b < 2*r]
            assert slopes and all(length <= t < 2*length for t in slopes)
            for t in slopes:
                distribution[t] += F(1, 4*len(slopes))
        assert sum(distribution.values()) == 1
        change = {t: distribution[t]-F(1, length) for t in range(length, 2*length)}
        bias = max(abs(sum(float(p)*exp(2j*pi*t*h/period) for t, p in change.items()))
                   for h in range(period))
        for i, j in combinations(range(8), 2):
            flags = [((47*x+13)**3 % 179) % 7 < 2 for x in range(period)]
            first = [x for x in range(start+2*i*length) if flags[x]]
            second = {x for x in range(start+2*j*length) if flags[x]}
            def count(t):
                hits = sum(0 <= x-i*t+v < start+blur and x+(j-i)*t in second
                           for v in range(blur) for x in first)
                return F(hits, blur)
            diff = F(0)
            for t, mass in change.items():
                direct = sum(flags[a+i*t] and flags[a+j*t] for a in range(start))
                assert count(t) >= direct
                exact += count(t) == direct
                missed += direct > sum(flags[x] and flags[x+(j-i)*t] for x in range(start))
                diff += mass*count(t)
            assert abs(float(diff)) <= bias*((start+blur)*len(first)*len(second)/blur)**.5+1e-10
            cases += 1
    assert missed
    print("weighted pairs, exact counts, unclipped misses", cases, exact, missed)


def check_polynomial(field, alpha, exponents=(1, 3, 5)):
    """Multiply the conjugate linear factors over the indicated field."""
    polynomial = [1]
    points = set()
    for power in exponents:
        point = field.power(alpha, power)
        for _ in range(field.degree):
            if point in points:
                break
            points.add(point)
            temp = [0]*(len(polynomial)+1)
            for j, v in enumerate(polynomial):
                temp[j] ^= field.mul(v, point)
                temp[j+1] ^= v
            point = field.mul(point, point)
            polynomial = temp
    assert all(c in (0, 1) for c in polynomial)
    word = sum(c << i for i, c in enumerate(polynomial))
    assert len(points) == len(exponents)*field.degree
    return word


def evaluate(field, poly, point):
    value = 0
    for j in reversed(range(poly.bit_length())):
        value = field.mul(value, point) ^ ((poly >> j) & 1)
    return value


def moment_decodes():
    for degree in (4, 24):
        field = Field(degree)
        alpha = field.generator()
        if degree == 24:
            polynomial = check_polynomial(field, alpha)
            assert polynomial.bit_length() == 73
            print("generator and binary polynomial", hex(alpha), hex(polynomial), polynomial.bit_count())
            for i in (1, 3, 5):
                assert not evaluate(field, polynomial, field.power(alpha, i))
            slots = (0, 1, 11, 31, 255, N//2, N-3, N-2)
        else:
            slots = range(15)
        tags = [field.power(alpha, i) for i in slots]
        assert len(set(tags)) == len(tags)
        assert field.power(alpha, field.order) == tags[0]
        cases = 0
        for size in range(4):
            for selected in combinations(tags, size):
                odd = [reduce(xor, (field.power(t, i) for t in selected), 0) for i in (1, 3, 5)]
                result = split_roots(field, locator(field, odd))
                assert set(result) == set(selected)
                cases += 1
        print("degree, small supports, endpoint collision", degree, cases, True)


def projected_row():
    # In degree 8 all three Frobenius orbits have the full size.
    field = Field(8)
    alpha = field.generator()
    root_poly = check_polynomial(field, alpha)
    assert root_poly.bit_length() == 25
    powers_of_alpha = powers(field, alpha, 255)
    stats = Counter()
    for width in (4, 8, 16):
        for k in (8, 9):
            xbound = 2**(2*k)
            step = 192
            edge = 7*xbound//8
            for r in (19, 23):
                # Toy inputs check the single remainder, including all turns,
                # independently of the large-prime sampling proof.
                b = 1
                shift = b*xbound-r*step//8
                assert 0 < shift < xbound
                offsets = [0]
                while len(offsets) < width:
                    offsets += [v+len(offsets)*shift for v in offsets]
                assert offsets == [i*shift for i in range(width)]
                xs = {r*(4*x*x-4)//8 for x in range(1, isqrt((edge-1)//4)+1, 2)}
                ys = {r*(3*y*y-3)//8 for y in range(1, isqrt((edge-1)//3)+1, 2)}
                # Expand the sparse toy polynomial over integers before reduction.
                coeffs = Counter(x+y for x in xs for y in ys)
                for j in range(8):
                    anchor = (3*xbound//4//step+1+j)*step+31
                    labels = [anchor+i*step for i in range(width)]
                    assert labels[-1] < edge
                    counts = Counter(i for i, _, _ in actual_points(labels))
                    actual = [i for i in range(width) if counts[i] % 2]
                    original = r*(anchor-7)//8
                    base, pos = divmod(original, xbound)
                    poly = shortened = wrong = 0
                    for i, offset in enumerate(offsets):
                        for turns in range(r+width+1):
                            if coeffs[pos+turns*xbound-offset] % 2:
                                poly ^= 1 << turns
                                if i % 2 == 0:
                                    shortened ^= 1 << turns
                        half = xbound//32
                        for turns in range((r+width+1)*32):
                            if coeffs[original % half+turns*half-offset] % 2:
                                wrong ^= 1 << turns
                    expected = sum(1 << (base+i) for i in actual)
                    assert poly == expected
                    response = divide(poly, root_poly)[1]
                    odd = []
                    for j0 in (1, 3, 5):
                        point = powers_of_alpha[j0]
                        answer = field.mul(evaluate(field, response, point), field.power(point, -base))
                        assert answer == reduce(xor, (powers_of_alpha[j0*i] for i in actual), 0)
                        odd.append(answer)
                    if len(actual) <= 3:
                        roots = split_roots(field, locator(field, odd))
                        assert set(roots) == {powers_of_alpha[i] for i in actual}
                        stats["decoded"] += 1
                    stats["rows"] += 1
                    stats["labels"] += width
                    stats["deleted factor"] += divide(shortened, root_poly)[1] != response
                    stats["wrong period"] += divide(wrong, root_poly)[1] != response
    print("row controls", dict(stats))
    assert stats["decoded"] and stats["deleted factor"] and stats["wrong period"]


def inverse_controls():
    # Check the exact support of the inverse by polynomial multiplication.
    cases = 0
    for period in (16, 32, 64):
        for width in (2, 4, 8):
            for v in (1, 3, 5):
                for factor in (0b1011, 0b10011):
                    modulus = sum(1 << (period*j) for j in range(factor.bit_length()) if factor >> j & 1)
                    kernel = sum(1 << (i*v) for i in range(width))
                    inverse = 0
                    for j in range(period//width):
                        inverse ^= (1 ^ (1 << v)) << (width*j*v)
                    residue = divide(multiply(kernel, inverse), modulus)[1]
                    assert residue == divide(1 ^ (1 << (period*v)), modulus)[1] != 0
                    assert len({(i+width*j)*v % period for i in (0, 1)
                                for j in range(period//width)}) == 2*period//width
                    cases += 1
    print("inverse controls", cases)


if __name__ == "__main__":
    probability()
    moment_decodes()
    projected_row()
    inverse_controls()
    boundary_checks()
    weighted_controls()

