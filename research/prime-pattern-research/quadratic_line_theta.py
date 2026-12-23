"""Dyadic projective theta descent for one-layer block parity."""

from collections import Counter
from functools import cache
from itertools import product
from math import factorial, gcd, isqrt
from time import process_time

import numpy as np

from primitive import multiply
from quadratic_linear import projective_directions
from quadratic_theta_block import theta


LIMIT = 1023
MASK = (1 << (LIMIT+1))-1


def pack(series):
    return sum(1 << n for n, count in series.items() if count % 2)


def convolution(left, right, first=1, second=1):
    table = Counter()
    for i, a in left.items():
        for j, b in right.items():
            degree = first*i+second*j
            if degree <= LIMIT:
                table[degree] += a*b
    return table


def submasks(n):
    m = n
    while m:
        yield m
        m = (m-1) & n
    yield 0


@cache
def powers(n):
    """Exponents of X in U^n+V^n over F2 with U+V=X and UV=P."""
    if not n:
        return ()
    if n == 1:
        return (1,)
    if n % 2 == 0:
        return tuple(2*i for i in powers(n//2))
    # P_n = X P_{n-1} + P P_{n-2}. Account for the product exponent by homogeneity.
    return tuple({i+1 for i in powers(n-1)} ^ set(powers(n-2)))


def transfer(terms, cutoff=None):
    result = set()
    for a, b, c in terms:
        for s in powers(abs(a-b)):
            twice = a+b-s
            for k in submasks(c):
                item = s, twice+k, 4*(twice+c-k)
                if cutoff is not None and sum(item) > cutoff:
                    continue
                if item in result:
                    result.remove(item)
                else:
                    result.add(item)
    return result


def formal_checks():
    terms = {(1, 2, 8)}
    levels = []
    for depth in range(5):
        levels.append(terms)
        assert all(a % 2 and b % 2 == 0 and b >= 2 and c % 8 == 0 for a, b, c in terms)
        weight = max(2*(a+b)+c for a, b, c in terms)
        vertex = 8*(4**(depth+1)-1)//3
        assert [(a, b, c) for a, b, c in terms if 2*(a+b)+c == weight] == [(1, 2, vertex)]
        if depth:
            edge = [(a, b, c) for a, b, c in terms if a == 1 and 4*b+c == 8+vertex]
            assert len(edge) == 2**depth
        degree = min(sum(term) for term in terms)
        low = sorted(term for term in terms if sum(term) == degree)
        print("Depth, size, minimum degree, first minima, max weight",
              depth, len(terms), degree, low[:5], weight)
        if depth < 4:
            terms = transfer(terms)
    return levels


def evaluate(terms, state, counts):
    @cache
    def power(i, n):
        if n == 0:
            return 1
        if n == 1:
            return state[i]
        low = power(i, n//2)
        counts["power products"] += 1
        square = multiply(low, low) & MASK
        if n % 2:
            counts["power products"] += 1
            return multiply(square, state[i]) & MASK
        return square

    starts = [(s & -s).bit_length()-1 if s else LIMIT+1 for s in state]
    value = 0
    for term in terms:
        if sum(i*j for i, j in zip(starts, term)) > LIMIT:
            counts["degree omissions"] += 1
            continue
        counts["retained"] += 1
        product_bits = multiply(power(0, term[0]), power(1, term[1])) & MASK
        value ^= multiply(product_bits, power(2, term[2])) & MASK
        counts["term products"] += 2
    power.cache_clear()
    return value


def unsigned_rows(odd, direction):
    p, q = direction
    rows = []
    radius = isqrt(LIMIT)
    for x in range(radius+1):
        start = -radius if x else 1
        for y in range(start, radius+1):
            if x*x+y*y <= LIMIT and (x*q-y*p) % odd == 0:
                rows.append((x, y))
    return rows


def line_series(rows, width, slope):
    odd, difference = Counter(), Counter()
    for x, y in rows:
        residue = (y-slope*x) % width
        size = x*x+y*y
        if not residue and size % 2:
            odd[size] += 1
        if residue == width//2:
            difference[size] += 1
    return odd, difference


def initial_state(rows):
    series = (line_series(rows, 8, 2)[0], line_series(rows, 8, 6)[0], line_series(rows, 4, 2)[1])
    return tuple(map(pack, series))


def inverse_checks(rows, width, slope, counts):
    def orient(w):
        x, y = w
        assert x % 2
        return w if x % 4 == 1 else (-x, -y)

    children = [[orient((x, y)) for x, y in rows if x % 2 and (y-t*x) % (2*width) == 0]
                for t in (slope, slope+width)]
    for a, b in product(*children):
        u = tuple((i+j)//2 for i, j in zip(a, b))
        w = tuple((i-j)//4 for i, j in zip(a, b))
        assert all(i+j == 2*x and i-j == 4*y for i, j, x, y in zip(a, b, u, w))
        assert (u[1]-slope*u[0]) % width == width//2
        assert (w[1]-slope*w[0]) % (width//2) == width//4
        restored = {orient(tuple(x+sign*2*y for x, y in zip(u, w))) for sign in (-1, 1)}
        assert restored == {a, b}
        counts["inverse pairs"] += 1


def line_table(odd, direction, depth, levels, counts):
    rows = unsigned_rows(odd, direction)
    counts["unsigned rows"] += len(rows)
    totals = []
    for k in range(3, depth+1):
        width = 2**k
        integer = Counter()
        binary = 0
        for t in range(2, width, 8):
            node, difference = line_series(rows, width, t)
            sibling = line_series(rows, width, t+width//2)[0]
            parent_diff = line_series(rows, width//2, t)[1]
            left = line_series(rows, width*2, t)[0]
            right = line_series(rows, width*2, t+width)[0]
            assert left+right == node
            assert difference == sibling+Counter({4*i: n for i, n in parent_diff.items() if 4*i <= LIMIT})
            assert convolution(left, right) == convolution(sibling, parent_diff, 2, 8)
            if k <= 4:
                inverse_checks(rows, width, t, counts)
            integer.update(convolution(left, right, 1, 2))
            integer.update(convolution(right, left, 1, 2))
            a, b = pack(left), pack(right)
            binary ^= multiply(multiply(a, b) & MASK, a ^ b) & MASK
            counts["parent lines"] += 1
            counts["empty child"] += not left or not right
        assert binary == pack(integer)
        assert binary == evaluate(levels[k-3], initial_state(rows), counts)
        counts["subtree checks"] += 1
        totals.append(integer)
    return totals


def parity_queries(cases, needed, levels):
    """Compute the requested bits using only the three base series per odd line."""
    counts = Counter()
    queries = {}
    start = process_time()
    for modulus in sorted(needed):
        binary = modulus & -modulus
        odd = modulus//binary
        terms = levels[binary.bit_length()-4]
        total = 0
        for direction in projective_directions(odd):
            rows = unsigned_rows(odd, direction)
            total ^= evaluate(terms, initial_state(rows), counts)
            counts["initial triples"] += 1
        queries[modulus] = total
    calculated = process_time()
    answers = {}
    for a, spacing, slots in cases:
        for s in reversed(slots):
            bit = (queries[spacing*s//2] >> a) & 1
            for t in range(3*s, slots.stop, 2*s):
                bit ^= answers[a, spacing, t]
                counts["inversion XORs"] += 1
            answers[a, spacing, s] = bit
    print("Trace queries, bases and evaluation CPU, inversion CPU",
          len(queries), calculated-start, process_time()-calculated, dict(counts))
    return answers


def low_terms(depth):
    length = 2**((depth+1)//2)
    width = 2**(depth+1)//length
    for a in range(2*width//3+1, width):
        if a % 2:
            first = a*a+2*(a-width)**2
            middle = length*(3*a-2*width)
            last = 3*length*length
            assert first*last-middle**2 == 2*(length*width)**2
            assert 0 < middle < min(first, last)
            yield first-middle, middle, 4*(last-middle)


def exposed(levels):
    counts = Counter()
    for depth, terms in enumerate(levels):
        for monomial in low_terms(depth):
            assert sum(monomial) < 2**(depth+5) and monomial in terms
            counts["formal terms"] += 1
    for odd in range(5001, 6000, 2):
        a = next((a for a in range(1, isqrt(6*odd//5)+1, 4)
                  if odd < a*a+4 and gcd(a*a+4, odd) == 1), None)
        if a is None:
            continue
        first = a*a+4
        j = (2*a*odd+first)//(2*first)
        dot = -abs(2*(j*first-odd*a))
        last = (2*a*j-2*odd)**2+16*j*j
        assert first*last-dot*dot == 16*odd*odd
        assert gcd(first, dot) == 1 and 0 < -dot < min(first, last)
        orders = first, first+last+2*dot, last//4
        assert max(orders) < 18*odd and first % 8 == orders[1] % 8 == 5
        for depth in (5, 8, 12):
            degrees = [sum(i*j for i, j in zip(term, orders)) for term in low_terms(depth)]
            assert len(set(degrees)) == len(degrees)
            assert all(d % 8 == 7 and d < 60*odd*2**(depth+3) for d in degrees)
            counts["leading orders"] += len(degrees)
        counts["odd specializations"] += 1
    assert 40**512 * 2**1100 < factorial(512)
    assert 9+29*511 < 14_829 and 15_000-98 > 14_829
    assert 55_365_474-3 == 55_365_471
    print("Exposed family", dict(counts))


def recover():
    counts = Counter()
    start = process_time()
    levels = formal_checks()
    # The total degree cannot decrease under transfer.
    low = {term for term in levels[-1] if sum(term) <= LIMIT}
    levels.append(transfer(low, LIMIT))
    print("Depth five terms through degree", LIMIT, len(levels[-1]))
    print("Formal setup CPU", process_time()-start)
    exposed(levels)
    rows = unsigned_rows(1, (0, 0))
    lower_left = line_series(rows, 8, 2)[0]
    lower_right = line_series(rows, 8, 6)[0]
    assert lower_left == lower_right
    assert 2*convolution(lower_left, lower_right, 1, 2)[15] == 2
    assert len(theta(15**2-2*8**2)) == 1
    table = {}
    cases = []
    for a in range(7, LIMIT+1, 8):
        for spacing in ((16, 32, 48, 64, 80, 96) if a <= 511 else (512,)):
            last = isqrt((a*a-1)//2)//spacing
            slots = range(1, last+1, 2)
            if not slots or any(gcd(a, spacing*s) > 1 for s in slots):
                continue
            cases.append((a, spacing, slots))
    needed = {spacing*s//2 for _, spacing, slots in cases for s in slots}
    answers = parity_queries(cases, needed, levels)
    start = process_time()
    for odd in sorted({n//(n & -n) for n in needed}):
        depth = max((n & -n).bit_length()-1 for n in needed if n//(n & -n) == odd)
        if odd in (1, 3, 5):
            depth = 8
        for k in range(3, depth+1):
            table[odd*2**k] = Counter()
        for direction in projective_directions(odd):
            values = line_table(odd, direction, depth, levels, counts)
            for k, series in enumerate(values, 3):
                table[odd*2**k].update(series)
    setup = process_time()-start
    start = process_time()
    for a, spacing, slots in cases:
        recovered = {}
        for s in reversed(slots):
            value = table[spacing*s//2][a]
            recovered[s] = value-sum(recovered[t] for t in range(3*s, slots.stop, 2*s))
            reference = len(theta(a*a-2*(spacing*s)**2))
            assert recovered[s] == reference
            assert answers[a, spacing, s] == reference % 2
            if spacing == 512:
                counts["deep labels"] += 1
                counts["deep odd"] += reference % 2
            counts["slots"] += 1
            counts["odd slots"] += reference % 2
            counts["multiplicity"] += reference > 1
        assert sum(recovered.values()) == table[spacing//2][a]
        counts["blocks"] += 1
        counts["empty blocks"] += not any(recovered.values())
    print("Line and count controls", dict(counts))
    print("Setup with controls, recovery with reference CPU", setup, process_time()-start)


def kernel_symmetry():
    total = 0
    for modulus in (2, 3, 4, 6, 8, 9, 10, 12, 15, 16):
        a, b, c, d = np.indices((modulus,)*4, dtype=np.int64).reshape(4, -1)
        mask = np.zeros(len(a), dtype=np.int64)
        for x, y in projective_directions(modulus):
            mask += ((a*y-b*x) % modulus == 0) & ((c*y-d*x) % modulus == 0)
        transformed = np.fft.fftn(mask.reshape((modulus,)*4))
        assert np.max(abs(transformed.ravel()-modulus**2*mask)) < 1e-6
        total += len(mask)
    print("Self-dual kernel frequencies", total)


if __name__ == "__main__":
    recover()
    kernel_symmetry()
