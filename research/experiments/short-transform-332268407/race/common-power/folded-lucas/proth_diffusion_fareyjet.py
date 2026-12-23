"""Small auxiliary polynomials for the fixed binary section and its interval sums."""

from collections import Counter
from itertools import combinations
from math import comb, isqrt, prod
from time import process_time

from flint import arb, ctx, fmpz, fmpz_mat, fmpz_poly


def monomials(d):
    return [(i, t-i) for t in range(d+1) for i in range(t+1)]


def weights(m, length, d):
    """First N Taylor weights, including repeats."""
    size = comb(d+2, 2)
    cap = (d+2)*max(length, m)
    values = [i*length+j*m for j in range(cap//m+1)
              for i in range(1+(cap-j*m)//length)]
    values.sort()
    assert len(values) >= size
    return sum(values[:size]), values[size-1]


def thresholds():
    m = 332_192_807
    bound = (m-3)//2+32
    for d in (1, 2, 3, 6, 12, 32, 64, 128):
        size = comb(d+2, 2)
        height = bound*d*(d+1)*(d+2)//3
        penalty = size*(arb(size-1)/4+arb(size).log()/arb(2).log()/2)
        low, high = m//4, (m+1)//2
        while high-low > 1:
            middle = (low+high)//2
            score, _ = weights(m, middle, d)
            if score-height > penalty:
                high = middle
            else:
                low = middle
        score, precision = weights(m, high, d)
        assert score-height > penalty and weights(m, low, d)[0]-height < penalty
        assert weights(m, m//4, d)[0] <= height
        print("Degree, dimension, low bits, sufficient precision, margin",
              d, size, high, precision, (score-height-penalty).str(10))


def polynomial_jets(residue, length, m, precision, terms):
    """Return the constrained Taylor rows for the simple branch z+2z²+a²=5·2^(m−3)+W."""
    slots = [(i, j) for j in range((precision-1)//m+1)
             for i in range((precision-1-j*m)//length+1)]
    moduli = {p: 1 << (precision-p[0]*length-p[1]*m) for p in slots}
    initial = 5 << (m-3)
    bits = 1
    base = (initial-residue**2) % 2
    while bits < precision:
        bits = min(precision, bits*2)
        modulus = 1 << bits
        base = (base-(base+2*base*base+residue**2-initial)*pow(1+4*base, -1, modulus)) % modulus
    inverse = pow(1+4*base, -1, 1 << precision)
    z = {(0, 0): base}
    source = {(1, 0): -2*residue, (2, 0): -1, (0, 1): 1}
    products = {}
    for i, j in slots:
        pairs = [((u, v), (i-u, j-v)) for u in range(i+1) for v in range(j+1)]
        products[i, j] = pairs
        if i+j:
            middle = sum(z[u]*z[v] for u, v in pairs[1:-1])
            z[i, j] = (source.get((i, j), 0)-2*middle)*inverse % moduli[i, j]
    powers = {(0, 0): {(0, 0): 1}}
    for i, j in terms[1:]:
        if i:
            previous = powers[i-1, j]
            powers[i, j] = {(u, v): (residue*previous.get((u, v), 0)
                                     +previous.get((u-1, v), 0)) % moduli[u, v]
                            for u, v in slots}
        else:
            previous = powers[0, j-1]
            powers[i, j] = {s: sum(previous.get(a, 0)*z[b] for a, b in products[s]) % moduli[s]
                            for s in slots}
    evaluations = [[powers[t].get(s, 0) for s in slots] for t in terms]
    return evaluations, [moduli[s] for s in slots]


def short_vectors(residue, length, m, precision, d, size):
    terms = monomials(d)
    rows, moduli = polynomial_jets(residue, length, m, precision, terms)
    height = [size**(i+j) for i, j in terms]
    n, k = len(rows), len(moduli)
    # In the row lattice, zero on the left is the simultaneous congruence kernel.
    block = [row+[height[i] if j == i else 0 for j in range(n)] for i, row in enumerate(rows)]
    block.extend([[value if i == j else 0 for i in range(k)]+[0]*n
                  for j, value in enumerate(moduli)])
    basis = fmpz_mat(block).hnf().tolist()[k:]
    assert all(not any(row[:k]) for row in basis)
    reduced = fmpz_mat([row[k:] for row in basis]).lll(gram="exact").tolist()
    short = []
    for row in reduced:
        if sum(map(abs, row)) >= 1 << precision:
            continue
        coeffs = [int(c)//scale for c, scale in zip(row, height, strict=True)]
        assert all(c == value*scale for c, value, scale in zip(row, coeffs, height, strict=True))
        assert all(sum(v*r[j] for v, r in zip(coeffs, rows, strict=True)) % modulus == 0
                   for j, modulus in enumerate(moduli))
        short.append([fmpz_poly([coeffs[terms.index((i, j))] for j in range(d-i+1)])
                      for i in range(d+1)])
    return short


def reduce_circle(poly, k):
    """Divide by a²+2z²+z−k, canceling completely vanishing factors."""
    factor = fmpz_poly([k, -1, -2])
    removed = 0
    values = list(poly)
    while True:
        while len(values) > 1 and not values[-1]:
            values.pop()
        quotient = [fmpz_poly() for _ in range(max(0, len(values)-2))]
        for i in range(len(values)-1, 1, -1):
            quotient[i-2] = values[i]
            values[i-2] += values[i]*factor
        even, odd = values[0], values[1] if len(values) > 1 else fmpz_poly()
        norm = even**2-factor*odd**2
        if norm:
            return norm, removed
        assert quotient and any(quotient)
        values = quotient
        removed += 1


def shared_resultant(left, right):
    """Eliminate a in two degree-at-most-two relations, retaining a polynomial in z."""
    c, b, a = left
    f, e, d = right
    if not a and not d:
        return b*f-c*e
    return (a*f-c*d)**2-(a*e-b*d)*(b*f-c*e)


def recover(residue, length, m, precision, degree, height, labels, stats):
    rows = short_vectors(residue, length, m, precision, degree, height)
    if len(rows) == comb(degree+2, 2):
        stats["empty"] += 1
        return set()
    if not rows:
        stats["refine"] += 1
        if 1 << length >= height:
            result = set()
            for k, i in labels.items():
                square = 1+8*(k-residue**2)
                if residue and square > 0 and isqrt(square)**2 == square:
                    root = isqrt(square)
                    signed = root if root % 4 == 1 else -root
                    result.add((i, residue, (signed-1)//4))
            stats['direct'] += 1
            return result
        return set().union(*(recover(a, length+1, m, weights(m, length+1, degree)[1],
                                     degree, height, labels, stats)
                             for a in (residue, residue+(1 << length))))
    found = set()
    def check(z, k):
        value = k-z-2*z*z
        if value > 0:
            a = isqrt(value)
            if a*a == value and a % (1 << length) == residue:
                found.add((labels[k], a, z))
    if degree == 2:
        for left, right in combinations(rows, 2):
            eliminant = shared_resultant(left, right)
            if eliminant:
                stats["shared"] += 1
                for z, _ in eliminant.roots():
                    z = int(z)
                    poly = fmpz_poly([int(c(z)) for c in left])
                    if not poly:
                        poly = fmpz_poly([int(c(z)) for c in right])
                    if not poly:
                        for k in labels:
                            check(z, k)
                        continue
                    for a, _ in poly.roots():
                        a = int(a)
                        k = a*a+z+2*z*z
                        if a > 0 and k in labels:
                            check(z, k)
                return found
    stats["fibres"] += 1
    for k in labels:
        eliminant, removed = reduce_circle(rows[0], k)
        stats["stripped"] += removed
        for z, _ in eliminant.roots():
            check(int(z), k)
    return found


def solve(r, count, degree, length):
    m = 2*r+3
    labels = {29*((1+6*i) << r)**2: i for i in range(count)}
    top = max(labels)
    height = isqrt(top+(1 << m))+2
    assert height**2-height-top >= 1 << m
    precision = weights(m, length, degree)[1]
    stats = Counter()
    actual = set()
    for residue in range(1 << length):
        actual.update(recover(residue, length, m, precision, degree, height, labels, stats))
    return actual, labels, stats


def compare(r, count, degree, length):
    start = process_time()
    actual, labels, stats = solve(r, count, degree, length)
    solved = process_time()
    expected = set()
    for k, i in labels.items():
        for a in range(1, isqrt(k)+1):
            n = 1+8*(k-a*a)
            root = isqrt(n)
            if root*root == n:
                signed = root if root % 4 == 1 else -root
                expected.add((i, a, (signed-1)//4))
    scanned = process_time()
    assert actual == expected
    flags = Counter(i for i, a, z in actual)
    packed = 0
    for k, i in labels.items():
        tau = prod(e+1 for _, e in fmpz(1+8*k).factor())
        assert flags[i] % 2 == (tau//2) % 2
        if flags[i] % 2:
            packed ^= ((k >> (2*r+3)) % (1 << 17)) | (1 << 17)
    factored = process_time()
    print("r, labels, degree, bits, points, packed, stats", r, count, degree, length,
          len(actual), packed, dict(stats))
    print("CPU lattice / square / factor", solved-start, scanned-solved, factored-scanned)


def positive_controls():
    """Use Cornacchia independently to supply occupied classes at much larger exponents."""
    for r, i in ((64, 1), (96, 20), (160, 110), (320, 7)):
        k = 29*((1+6*i) << r)**2
        n = 8*k+1
        assert fmpz(n).is_prime()
        x = int(fmpz(n-2).sqrtmod(n))
        prev, x = n, min(x, n-x)
        while x*x > n:
            prev, x = x, prev % x
        a = isqrt((n-x*x)//8)
        assert x*x+8*a*a == n
        z = ((x if x % 4 == 1 else -x)-1)//4
        m = 2*r+3
        height = isqrt(k+(1 << m))+2
        for degree in (2, 3, 4):
            size = comb(degree+2, 2)
            penalty = size*(arb(size-1)/4+arb(size).log()/arb(2).log()/2)
            mass = arb(height).log()/arb(2).log()*degree*(degree+1)*(degree+2)/3
            length = m//4
            while weights(m, length, degree)[0] <= mass+penalty:
                length += 1
            precision = weights(m, length, degree)[1]
            residue = a % (1 << length)
            stats = Counter()
            result = recover(residue, length, m, precision, degree, height, {k: i}, stats)
            assert not stats["refine"] and result == {(i, a, z)}
            print("Occupied bit length, degree, low bits, method", n.bit_length(),
                  degree, length, "shared" if stats["shared"] else "fiber")
        # Force removal of a repeated circle component, then recover the known roots.
        f = fmpz_poly([-k, 1, 2])
        relation = [f**2, fmpz_poly(), 2*f, fmpz_poly(), fmpz_poly([1])]
        marked = [c*fmpz_poly([-z, 1]) for c in relation]
        norm, removed = reduce_circle(marked, k)
        assert removed == 2 and norm == fmpz_poly([-z, 1])**2


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    thresholds()
    positive_controls()
    for args in ((4, 2, 2, 9), (5, 3, 2, 9), (5, 1, 3, 7), (8, 2, 2, 11),
                 (9, 1, 2, 9), (10, 1, 2, 10), (12, 1, 2, 11)):
        compare(*args)
    print("Total CPU", process_time()-start)
