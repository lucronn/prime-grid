"""Quadratic projection and binary sections of the projective line trace."""

from collections import Counter, defaultdict
from functools import cache
from math import gcd, isqrt
from time import process_time

from flint import fmpz

from cubic_orientation import crt
from primitive import multiply
from quadratic_line_theta import (
    LIMIT, MASK, evaluate, initial_state, projective_directions,
    submasks, theta, transfer, unsigned_rows,
)
from smooth import row_rank


@cache
def constant_power(exponent, conjugate):
    """Constant coordinate of u^exponent or v^exponent in x,w monomials."""
    if not exponent:
        return {(0, 0)}
    if exponent == 1:
        return {(0, 1), (1, 0)} if conjugate else {(0, 1)}
    # Both roots satisfy u^2=xu+w^2. Evaluating at t=0 breaks this relation.
    first = {(a+1, b) for a, b in constant_power(exponent-1, conjugate)}
    second = {(a, b+2) for a, b in constant_power(exponent-2, conjugate)}
    return first ^ second


def project(terms):
    result = set()
    for a, b, c in terms:
        for i, j in constant_power(abs(a-b), a < b):
            common = j+2*min(a, b)
            for k in submasks(c+1):
                result.symmetric_difference_update([(i, common+4*k, common+4*(c+1-k))])
    return result


def projections():
    start = process_time()
    original = {(1, 2, 8)}
    normalized = {(0, 0, 0)}
    levels = []
    for depth in range(5):
        terms = {(2*a+1, 2*b+2, 8*c+8) for a, b, c in normalized}
        assert terms == original
        if depth == 2:
            powers = Counter(b for _, b, _ in original)
            assert {k for k, v in powers.items() if v % 2} == {4, 6, 10, 12, 14, 18, 34, 42}
            z = (1 << 4) + 1
            scalar = multiply(z, (1 << 16) ^ (1 << 4))
            exact = scalar ^ multiply(z, (1 << 2) ^ (1 << 1))
            assert scalar != exact
            assert multiply(exact, exact) << 2 == sum(1 << k for k, v in powers.items() if v % 2)
        levels.append(original)
        if depth < 4:
            normalized = project(normalized)
            original = transfer(original)
    print("Projection sizes, CPU", [len(level) for level in levels], process_time()-start)
    return levels


def split(terms, modulus):
    columns = defaultdict(list)
    for a, b, c in terms:
        assert c % 4 == 0
        powers = a, b, c//4
        low = tuple(x % modulus for x in powers)
        high = tuple(x//modulus for x in powers)
        columns[high].append(low)
    return columns


def formal_rank(columns):
    indices = {}
    vectors = []
    for terms in columns.values():
        column = 0
        for term in terms:
            column ^= 1 << indices.setdefault(term, len(indices))
        vectors.append(column)
    return row_rank(vectors)


def section(poly, modulus):
    """Extract all coefficients 0 <= M*j+M-1 <= LIMIT with their carries."""
    result = 0
    while poly:
        bit = poly & -poly
        index = bit.bit_length()
        if index % modulus == 0:
            result |= 1 << (index//modulus-1)
        poly ^= bit
    return result


def contract(columns, state, modulus, counts):
    x, y, e = state
    square = multiply(e, e) & MASK
    values = x, y, multiply(square, square) & MASK
    orders = [(v & -v).bit_length()-1 if v else LIMIT+1 for v in values]
    tail_mask = (1 << ((LIMIT+1)//modulus))-1

    @cache
    def power(i, n):
        if n == 0:
            return 1
        if n == 1:
            return values[i]
        root = power(i, n//2)
        result = multiply(root, root) & MASK
        if n % 2:
            result = multiply(result, values[i]) & MASK
        return result

    @cache
    def monomial(term):
        if sum(degree*order for degree, order in zip(term, orders)) > LIMIT:
            return 0
        a, b, c = term
        pair = multiply(power(0, a), power(1, b)) & MASK
        return multiply(pair, power(2, c)) & MASK

    @cache
    def residue(term):
        return section(monomial(term), modulus)

    result = 0
    vectors = []
    for high, terms in columns.items():
        low = 0
        for term in terms:
            low ^= residue(term)
        if low:
            vectors.append(low)
            result ^= multiply(low, monomial(high) & tail_mask) & tail_mask
    counts["columns"] += len(columns)
    counts["nonzero columns"] += len(vectors)
    counts["distinct low powers"] += residue.cache_info().misses
    power.cache_clear()
    monomial.cache_clear()
    residue.cache_clear()
    return result, row_rank(vectors)


def rank_checks(levels):
    counts = Counter()
    start = process_time()
    states = [initial_state(unsigned_rows(odd, direction))
              for odd in (1, 3, 5, 7) for direction in projective_directions(odd)]
    for depth, terms in enumerate(levels):
        reference = [evaluate(terms, state, Counter()) for state in states]
        report = []
        for modulus in (8, 16, 32, 64):
            columns = split(terms, modulus)
            rank = formal_rank(columns)
            ranks = []
            for state, expected in zip(states, reference):
                result, actual = contract(columns, state, modulus, counts)
                assert result == section(expected, modulus) and actual <= rank
                ranks.append(actual)
                counts["checks"] += 1
                counts["zero results"] += not result
                counts["cancelled despite rank"] += bool(actual and not result)
            report.append((rank, max(ranks), sum(r > 0 for r in ranks)))
        print("Depth, (formal rank, max section rank, nonzero ranks)", depth, report)
    print("Section checks CPU", process_time()-start, dict(counts))


def slot_checks(levels):
    cases = []
    for a in range(7, LIMIT+1, 8):
        for spacing in ((16, 32, 48, 64, 80, 96) if a <= 511 else (512,)):
            slots = range(1, 1+isqrt((a*a-1)//2)//spacing, 2)
            if slots and all(gcd(a, spacing*s) == 1 for s in slots):
                cases.append((a, spacing, slots))
    needed = {spacing*s//2 for _, spacing, slots in cases for s in slots}
    start = process_time()
    # Only depth five uses truncated formal input, as in the original comparison.
    fifth = transfer({term for term in levels[-1] if sum(term) <= LIMIT}, LIMIT)
    tables = [split(terms, 8) for terms in [*levels, fifth]]
    setup = process_time()
    counts = Counter()
    queries = {}
    for level in sorted(needed):
        power = level & -level
        odd = level//power
        columns = tables[power.bit_length()-4]
        total = 0
        for direction in projective_directions(odd):
            state = initial_state(unsigned_rows(odd, direction))
            total ^= contract(columns, state, 8, counts)[0]
            counts["directions"] += 1
        queries[level] = total
    evaluated = process_time()
    answers = {}
    for a, spacing, slots in cases:
        for s in reversed(slots):
            bit = (queries[spacing*s//2] >> (a//8)) & 1
            for t in range(3*s, slots.stop, 2*s):
                bit ^= answers[a, spacing, t]
                counts["XORs"] += 1
            answers[a, spacing, s] = bit
    recovered = process_time()
    for (a, spacing, s), bit in answers.items():
        assert bit == len(theta(a*a-2*(spacing*s)**2)) % 2
    assert len(answers) == 526 and sum(answers.values()) == 209
    print("Blocks, slots, odd, levels", len(cases), len(answers), sum(answers.values()), len(queries))
    print("Split setup, evaluation, recovery, reference CPU", setup-start, evaluated-setup,
          recovered-evaluated, process_time()-recovered, dict(counts))


SCALE = 1 << 256
GAMMA = int(fmpz(2*SCALE**3).root(3))-SCALE
METRIC = SCALE, -GAMMA, 16*SCALE+GAMMA**2//SCALE


def near_metric(entries, denominator, modulus):
    # All three scaled reference entries have error below 4/SCALE.
    assert SCALE > 2**32*modulus**3
    for entry, expected in zip(entries, METRIC):
        assert abs(entry-expected*denominator)*2**19*modulus**3 < SCALE*denominator


def physical_metric(base, odd):
    """Choose a progression near sqrt(odd), then verify the physical basis."""
    offset = isqrt((2*SCALE+GAMMA)*base**2//(2*SCALE))
    a = base**2+offset//4*4+1
    while gcd(a*a+4, odd) != 1:
        a += 4
    j = 2*base**2+1-a
    g = a, 2
    h = 2*a*j-2*odd, 4*j
    assert g[0]*h[1]-g[1]*h[0] == 4*odd
    assert (g[1]-2*g[0]) % 8 == 0 and (h[1]-2*h[0]) % 8 == 4
    return a*a+4, a*h[0]+2*h[1], h[0]**2+h[1]**2


def placement(metric, exponent, modulus, eta):
    determinant = 1 << exponent
    step = 1 << (exponent//4)
    width = isqrt(isqrt(72*determinant**2))
    height = determinant//width
    v2 = eta & -eta if eta else modulus
    residue = pow(eta//v2, -1, modulus//v2) if eta else 1
    v1 = width//step
    v1 += (residue-v1) % modulus
    assert v1 % 2 and (eta*v1-v2) % modulus == 0
    first, dot, last = metric
    unit = first+2*dot*eta+last*eta**2
    assert unit % 8 == 5
    root = next(u for u in range(1, modulus, 2) if (3*u*u*unit+1) % modulus == 0)
    target = 2*width//3+GAMMA*height//SCALE
    congruence = -(determinant//step)*pow(v2, -1, v1) % v1
    r1 = target+(crt(root, modulus, congruence, v1)-target) % (modulus*v1)
    r2 = (determinant//step+v2*r1)//v1
    s1, s2 = r1-step*v1, r2-step*v2
    assert r1*s2-r2*s1 == determinant
    assert r1 % 2 == s1 % 2 == 1 and r2 % 2 == s2 % 2 == 0
    a, b, c = r1*r1+2*s1*s1, r1*r2+2*s1*s2, r2*r2+2*s2*s2
    assert a*c-b*b == 2*determinant**2 and 0 < b < min(a, c)
    assert b*pow(a, -1, modulus) % modulus == eta
    root8 = isqrt(8*SCALE**2)
    assert max(a, c) < 10*determinant
    near_metric((root8*c, -root8*b, root8*a), determinant, modulus)
    weight = a*first+2*b*dot+c*last
    assert weight % modulus == modulus-1
    powers = a-b, b, c-b
    low = tuple(k % modulus for k in powers)
    high = tuple(k//modulus for k in powers)
    low_order = sum(i*j for i, j in zip(low, (first, first+2*dot+last, last)))
    assert low_order % modulus == modulus-1
    return low, high, low_order, weight


def metric_checks():
    start = process_time()
    total = 0
    for bits, shift in ((80, 1), (84, 3)):
        base = 1 << bits
        odd = base**4+shift
        metric = physical_metric(base, odd)
        near_metric(tuple(SCALE*x for x in metric), odd, 256)
        for exponent in (288, 289):
            for modulus in (8, 16, 32, 64, 128, 256):
                rows = [placement(metric, exponent, modulus, eta) for eta in range(0, modulus, 2)]
                low, high, orders, weights = zip(*rows)
                assert len(set(low)) == len(set(high)) == len(set(orders)) == modulus//2
                assert max(weights) < 16*odd*2**exponent
                total += len(rows)
    for bits in (1_000_000, 2_000_000):
        assert 24_140_073//4-3*bits-40 > 15_000
        assert 55_365_472//4-4*bits > 60
        assert 6*4096 < 2**18
    assert 27_682_736-3*9_227_572 == 20 and 16*37**3 < 2**20
    print("Exposed CRT placements, CPU", total, process_time()-start)


if __name__ == "__main__":
    levels = projections()
    rank_checks(levels)
    slot_checks(levels)
    metric_checks()

