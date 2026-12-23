"""Combined row valuation, mixed product, displacement and precision tests."""

from collections import Counter
from fractions import Fraction as Fr
from itertools import combinations, product
from math import factorial, gcd, prod

from prime_norm_half_curve import order
from prime_norm_half_lottery_pull import first, second
from prime_norm_half_lottery_relabel import unaries
from prime_norm_prefix import H
from theta_decode import Field


def threshold(bits, step, rows):
    return bits+(rows-1)*order(step)+order(factorial(rows-1))


def polynomial(delta, step, rows):
    return prod(delta-step*r for r in range(rows))


def incidence(value, level):
    """Reduce 2^(2h-1)/(value^2+2^(2h-1)) at two after canceling."""
    scale = 1 << (2*level-1)
    den = value**2+scale
    two = den & -den
    assert scale % two == 0
    return scale//two % 2


def shifted(value, level):
    unit = 1 << level
    return value**2+unit*value+unit**2


def individual():
    stats = Counter()
    for bits, b, odd, rows in product((5, 7, 9), (0, 1, 2), (1, 3), (1, 2, 4, 8)):
        size = 2**bits
        step = odd << b
        if (1 << b)*rows >= size:
            continue
        h = threshold(bits, step, rows)
        for delta in range(-2*size, 2*size+1):
            hit = sum((delta-r*step) % size == 0 for r in range(rows))
            bulk = polynomial(delta, step, rows)
            assert hit == (bulk % 2**h == 0) == incidence(bulk, h)
            assert order(shifted(bulk, h))-order(shifted(bulk, h-1)) == 2*hit
            if bulk:
                reduced = h-order(factorial(rows-1))
                stats["factorial omissions"] += hit != (bulk % 2**reduced == 0)
                if order(bulk) == h:
                    # The integral shift at the threshold loses integrality.
                    assert (bulk+2**h) % 2**(h+1) == 0
                    stats["valuation ties"] += 1
                faulty = order(bulk**2+2**(2*h))-order(bulk**2+2**(2*h-2))
                stats["middle omissions"] += faulty != 2*hit
            stats["thresholds"] += 1
    # Exact zeros hide the missing middle-row bit in the first period.
    for delta in range(512):
        hit = any((delta-r*6) % 256 == 0 for r in range(3))
        bulk = polynomial(delta, 6, 3)
        stats["three-row failures"] += hit != (bulk % 2**threshold(8, 6, 3) == 0)
    assert stats["three-row failures"] == 1, stats
    assert min(stats.values()) > 0, stats
    print("threshold controls", dict(stats))


def determinant(field, data):
    """Ordinary elimination in characteristic two, including singular cases."""
    rows = [row[:] for row in data]
    result = 1
    for j, row in enumerate(rows):
        pivot = next((i for i in range(j, len(rows)) if rows[i][j]), None)
        if pivot is None:
            return 0
        rows[j], rows[pivot] = rows[pivot], rows[j]
        row = rows[j]
        result = field.mul(result, row[j])
        inverse = field.inverse(row[j])
        for target in rows[j+1:]:
            if target[j]:
                ratio = field.mul(target[j], inverse)
                for k in range(j, len(rows)):
                    target[k] ^= field.mul(row[k], ratio)
    return result


def verify_pencil(field, edges, right_count, stats):
    """Use a compact submatrix of active edges after residue reduction."""
    xs = sorted({i for i, j, d, e in edges})
    ys = sorted({j for i, j, d, e in edges})
    degree = len(ys)
    assert degree < field.order
    total = len(xs)+len(ys)
    col = {j: len(xs)+k for k, j in enumerate(ys)}
    row = {i: k for k, i in enumerate(xs)}
    sums = [0]*right_count
    for i, j, d, e in edges:
        sums[j] ^= field.mul(d, e)
    answer = 0
    for z in range(1, field.order+1):
        matrix = [[int(i == j) for j in range(total)] for i in range(total)]
        for i, j, d, e in edges:
            matrix[row[i]][col[j]] = field.mul(z, d)
            matrix[col[j]][row[i]] = e
        value = determinant(field, matrix)
        predicted = 1
        for weight in sums:
            predicted = field.mul(predicted, 1 ^ field.mul(z, weight))
        assert value == predicted
        answer ^= field.mul(value, field.inverse(z))
        stats["determinants"] += 1
    return answer


def rectangle(field, left, right, origin, step, rows, bits, unit, stats, binary=False):
    size = 2**bits
    h = threshold(bits, step, rows)
    upper = lower = parity = 1
    z, w, zw = 0, 0, 0
    direct, wanted, edges = 0, 0, []
    for i, x in enumerate(left):
        d = 1 if binary else field.power(unit, x-origin)
        for j, y in enumerate(right):
            e = 1 if binary else field.power(unit, y)
            delta = x+y-origin
            bulk = polynomial(delta, step, rows)
            upper *= shifted(bulk, h)
            lower *= shifted(bulk, h-1)
            parity *= bulk**2+2**(2*h-1)
            flag = incidence(bulk, h)
            if flag:
                zw ^= field.mul(z, e) ^ field.mul(w, d)
                z ^= d
                w ^= e
            for r in range(rows):
                diff = delta-r*step
                if diff % size == 0:
                    direct += 1
                    wanted ^= field.mul(d, e)
                if incidence(diff, bits):
                    edges.append((r*len(left)+i, j, d, e))
    assert order(upper)-order(lower) == 2*direct
    assert order(parity) % 2 == direct % 2
    assert len(edges) == direct
    assert zw ^ field.mul(z, w) == wanted
    assert verify_pencil(field, edges, len(right), stats) == wanted
    stats["mixed term alone wrong"] += zw != wanted
    stats["repeated keys"] += len({j for _, j, _, _ in edges}) < direct
    stats["tag cancellations"] += direct > 0 and wanted == 0
    stats["nonzero words"] += bool(wanted)
    stats["products"] += 1
    stats["pairs"] += len(left)*len(right)


def products():
    field = Field(4)
    stats = Counter()
    for bits in (5, 6, 7):
        size = 2**bits
        left, right = unaries(3*size)
        xs = [a for a, v, e in sorted(left, key=lambda rec: 2*rec[1]+rec[2])]
        ys = [b for b, t in sorted(right, key=lambda rec: rec[1])]
        unit = field.power(field.generator(), pow(size, -1, field.order))
        for shift, step, rows, binary in product((0, 7, 13), (2, 6), (2, 4), (False, True)):
            for x, y in ((xs, ys), (xs[:-2], ys[:len(ys)//2]), (xs[:3], ys)):
                rectangle(field, x, y, size+shift, step, rows, bits, unit, stats, binary)
    assert min(stats.values()) > 0
    print("products", dict(stats))


def guards():
    size, step = 2**14, 200
    field = Field(3)
    tag = field.generator()
    unit = field.power(tag, pow(step, -1, field.order))
    left, right = unaries(size-1)
    start = 3*size//4
    stats = Counter()
    for origin in range(start, start+75):
        if (96*(origin+size)+31) % 25 != 5:
            continue
        direct, via, hits = 0, 0, 0
        h = threshold(14, step, 4)
        for (x, v, e), (y, t) in product(left, right):
            delta = x+y-origin
            if incidence(polynomial(delta, step, 4), h):
                via ^= 1 | (field.power(unit, delta) << 1)
                hits += 1
            if delta in range(0, 4*step, step):
                direct ^= 1 | (field.power(tag, delta//step) << 1)
        assert via == direct
        stats["words"] += 1
        stats["hits"] += hits
    assert stats["words"] == 3 and stats["hits"] > 0
    print("protected", dict(stats))


def cauchy_orders(xs, ys, bits, stats):
    """Minimum valuations of minors, using the Cauchy determinant formula."""
    n = len(xs)
    shift = 2*bits-1
    den = [[min(shift, 2*order(x-y)) if x != y else shift for y in ys] for x in xs]
    matches = [[j for j, y in enumerate(ys) if (x-y) % n == 0] for x in xs]
    assert all(len(indices) == 1 for indices in matches)
    assert len({indices[0] for indices in matches}) == n
    predicted = []
    for row, (index,) in zip(den, matches):
        exponent = shift-row[index]
        assert all(shift-entry > exponent for j, entry in enumerate(row) if j != index)
        predicted.append(exponent)
    predicted.sort()
    # In Q(sqrt(2)), write alpha/(d+alpha) in a rational basis
    # and check that multiplying by d+alpha gives a constant.
    scale = 2**(bits-1)
    for i, x in enumerate(xs):
        for j, y in enumerate(ys):
            delta = x-y
            const, linear, norm = -2*scale**2, scale*delta, delta**2-2*scale**2
            assert delta*const+2*scale*linear == 0
            assert scale*const+delta*linear == scale*norm
            assert order(norm) == den[i][j]
            if delta:
                wrong = max(0, 2*(bits-order(delta)))
                stats["even exponent errors"] += wrong != shift-den[i][j]
            stats["displacements"] += 1
    for count in range(1, n+1):
        choices = list(combinations(range(n), count))

        def vandermonde(values, subset):
            return 2*sum(order(values[i]-values[j]) for i, j in combinations(subset, 2))

        lhs = {sub: vandermonde(xs, sub) for sub in choices}
        rhs = {sub: vandermonde(ys, sub) for sub in choices}
        minimum = min(count*shift+lhs[a]+rhs[b]-sum(den[i][j] for i in a for j in b)
                      for a in choices for b in choices)
        assert minimum == sum(predicted[:count])
        stats["minors"] += len(choices)**2
        stats["orders"] += 1
    stats["matrices"] += 1
    stats["full reduction"] += max(predicted) == 0
    stats["empty reduction"] += min(predicted) > 0
    return predicted


def smith():
    stats = Counter()
    for s, extra, branch, start in product((1, 2, 3), (1, 3, 5), (0, 1), (0, 7)):
        n = 2**s
        xs = [first(v, branch)-start for v in range(-n//2, n//2)]
        ys = [-second(t) for t in range(1-n//2, 1+n//2)]
        predicted = cauchy_orders(xs, ys, s+extra, stats)
        for retained in range(1, 2*extra+1):
            width = sum(x < retained for x in predicted)
            level = s+extra-retained//2
            count = sum((x-y) % 2**level == 0 for x, y in product(xs, ys))
            assert count == width
            stats["precisions"] += 1
        bad = ys[:-1]+[-second(1+n//2)]
        assert len({y % n for y in bad}) < n
        stats["broken permutations"] += 1
    assert stats["empty reduction"] and stats["even exponent errors"]
    print("Smith", dict(stats))


def column_bounds():
    stats = Counter()
    guards = (5, 11, 17)
    first_sum = sum(Fr(1, p) for p in guards)
    terms = 1+len(guards)+len(list(combinations(guards, 2)))
    for length, shift in product((29, 83, 197, 1031), range(13)):
        columns = [i for i in range(length) if gcd(i+shift, prod(guards)) == 1]
        assert len(columns) >= length*(1-first_sum)-len(guards)
        for modulus in (1, 7, 13, 21, 5):
            counts = Counter(i % modulus for i in columns)
            limit = Fr(length, modulus)*(1-first_sum+first_sum**2/2)+terms
            if modulus == 5:
                stats["shared errors"] += max(counts.values()) > limit
                continue
            assert max(counts.values()) <= limit
            stats["classes"] += modulus
    assert stats["shared errors"]
    print("guard densities", dict(stats))


def shared_column():
    stats = Counter()
    for b, odd in product((2, 3, 4), (1, 3)):
        base = 2**b
        size = 2**(3*b+3)
        step = 3*odd*base
        inverse = {(2*z*z-z) % size: z for z in range(-size//2, size//2)}
        assert len(inverse) == size
        for v in range(-base, base+1):
            for branch in (0, 1):
                z = -3*v-1 if branch else 3*v
                assert 3*first(v, branch) == 2*z*z-z
                stats["branches"] += 1
        for start in range(-base, base+1):
            root = inverse[start % size]
            linear = step*pow(4*root-1, -1, size)
            quad = -2*step**2*pow(4*root-1, -3, size)
            values = [inverse[(start+r*step) % size] for r in range(4)]
            for r, actual in enumerate(values):
                assert (root+r*linear+r*r*quad-actual) % size == 0
            assert 3*2*base < 4*base**2
            assert sum(abs(z) <= base for z in values) <= 2
            for i, j, k in combinations(range(4), 3):
                det = (j-i)*(values[k]-values[i])-(k-i)*(values[j]-values[i])
                volume = (j-i)*(k-i)*(k-j)
                assert order(det) == 2*b+1+order(volume)
                stats["determinants"] += 1
    print("shared column", dict(stats))


def prime_rank():
    guards, rows, exponent = 835_582, 1024, 89_005_648
    p = Fr("1.30288e-8")
    ratio = Fr("1.30289e-8")/p
    upper_sum = Fr(guards, 2**24)
    terms = 1+guards+guards*(guards-1)//2
    assert terms < 2**39
    for j in (74, 83, 96):
        width = 32766*2**j
        density = 1-upper_sum-Fr(guards, width)
        per_row = width*density*p
        penalty = (upper_sum**2/2+Fr(guards+terms*2**35, width))/density
        assert penalty < Fr(".00135")
        # log 2 > .69314. The sieve overhead is below 2^-190.
        within = 18*(1+Fr(1, 2**190))*Fr("1.12")/(Fr(".69314")*exponent*p*density)**2
        assert within < Fr("34.57")
        cross = ratio**2*(1+penalty)+Fr(1, 2**128)
        variance = within/rows+cross-1+1/(rows*per_row)
        assert variance < Fr(".0352")
        assert variance/Fr(".95")**2 < Fr(".04")
        assert rows*per_row/40 > 2**(j-7)
        assert 2*110_730_997+1+27 < H-59-j
        assert H-59-j < 3*110_730_997
        assert H//2+12 < 2*110_730_997+2
        print("precision, relative variance, loss bound, rank exponent",
              2*j, float(variance), float(variance/Fr(".95")**2), j-7)


def physical():
    k, m, b = H//2, H-59, 110_730_997
    rows = 1024
    h = m+(rows-1)*b+order(factorial(rows-1))
    assert order(factorial(rows-1)) == rows-1-10
    s, p = k-24, 2*b+4
    assert s < p < m
    assert 2*s-p == 110_730_794
    print("threshold, precision, count exponent, raw valuation lower exponent",
          h, 2*(m-p), 2*s-p, 2*s+10)


if __name__ == "__main__":
    physical()
    individual()
    products()
    guards()
    smith()
    column_bounds()
    shared_column()
    prime_rank()

