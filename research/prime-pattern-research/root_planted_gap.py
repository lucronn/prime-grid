"""Exact size bounds and finite determinant checks for the gaps of a numerator square."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import ceil, prod

from cubic_lift import centered
from cubic_short import X
from dyadic import N_BITS
from eta import SUPPLY
from probe import HI
from root_mixed_price import M
from root_real_price import BIAS
from structure import primes_through


def bounds():
    a = Q(N_BITS, M)
    # 2^305 times (1 + 2^-150) bounds |F|+|H| in units of ell.
    assert (1+Q(1, 2**159))*(1+Q(1, 2**316-1)) < 1+Q(1, 2**150)
    assert a-305-Q(2, 2**150) > Q(11803, 1000)
    lengths = {}
    for r in range(1, 24):
        half_log = Q((r**512-1).bit_length(), 1024)
        slack = 192+r*(half_log-Q(10803, 1000))
        if r == 23:
            assert slack < -4
            break
        assert 0 < slack <= 192-Q(17*r, 2)
        distance = abs(r*a-round(r*a))
        lengths[r] = 43+slack//distance
    assert max(lengths, key=lengths.get) == 5 and lengths[5] == 7715
    print("deterministic length, next highest", sorted(lengths.items(), key=lambda x: -x[1])[:2])

    for steps in (80, 128, 144):
        size = 0
        for r in range(1, 23):
            w = 192-Q(17*r, 2)
            assert 2**int(2*w) < 5**(2*steps) and 2**3 < 3**2
            denominator = 1 if 2*w < 3*steps else 3
            assert a+(w+5)/steps < Q(639, 2)
            choices = 1
            for j in range(1, r+1):
                hi = ceil(j*(a+(w+5)/steps))
                lo = ceil(j*a-w/steps)
                assert lo > 0 and hi >= lo
                choices *= 1+2*denominator*r*2**(hi-lo)//j
            size += choices
        risk = 1024*size*Q(314, 100)*7042*HI/X
        assert risk < Q(1, 2**{80: 15, 128: 58, 144: 66}[steps])
        print("length, polynomials, bits, full-bank risk", steps+42, size, size.bit_length(), float(risk))

    for bits, length in ((81, 170), (82, 122), (83, 122)):
        height = 1 << bits
        pairs = height**2
        if length == 122:
            pairs -= (height//2)**2+(height//3)**2-(height//6)**2
        log_sum = 4*sum(317*h+bits+29 for h in range(1, length+1))
        raw = 2*pairs*log_sum*Q(314, 100)*HI/X
        conditional = raw/(Q(1, 4)-BIAS)
        risk = SUPPLY*min(1, conditional)**32
        print("coefficient bits, length, raw, eligible, union", bits, length,
              float(raw), float(conditional), float(risk))


def determinant(rows):
    """Leibniz expansion independent of condensation. Only used at orders up to four."""
    r = len(rows)
    result = 0
    for perm in permutations(range(r)):
        inversions = sum(perm[i] > perm[j] for i in range(r) for j in range(i+1, r))
        result += (-1)**inversions*prod(rows[i][perm[i]] for i in range(r))
    return result


def hankel(y, t, r):
    return [y[t+i:t+i+r] for i in range(r)]


def condensation(y, p, counts):
    # Run Desnanot-Jacobi in both directions, never dividing by a possibly zero minor.
    previous = [1]*(len(y)+1)
    current = y
    for r in range(2, 5):
        new = [determinant(hankel(y, t, r)) for t in range(len(y)-2*r+2)]
        for t, value in enumerate(new):
            assert value % p**(r-1) == 0
            assert value*previous[t+2] == current[t]*current[t+2]-current[t+1]**2
            counts["minors"] += 1
            counts["singular"] += value == 0
        previous, current = current, new


def matrix_product(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def companion(y, r, steps, counts):
    first = hankel(y, 0, r)
    det = determinant(first)
    assert det
    coeff = []
    for i in range(r):
        replacement = [row[:i]+[y[t+r]]+row[i+1:] for t, row in enumerate(first)]
        coeff.append(Q(determinant(replacement), det))
    t = [[int(i == j+1) for j in range(r-1)]+[coeff[i]] for i in range(r)]
    power = [[int(i == j) for j in range(r)] for i in range(r)]
    for step in range(steps):
        assert matrix_product(hankel(y, step, r), t) == hankel(y, step+1, r)
        power = matrix_product(power, t)
        counts["companion shifts"] += 1
    final = hankel(y, steps, r)
    for j in range(1, r+1):
        indices = list(combinations(range(r), j))
        for rows, cols in product(indices, repeat=2):
            replaced = [row[:] for row in first]
            for i, k in zip(rows, cols):
                for u in range(r):
                    replaced[u][i] = final[u][k]
            minor = [[power[i][k] for k in cols] for i in rows]
            assert determinant(minor)*det == determinant(replaced)
            counts["exterior minors"] += 1


def controls():
    counts = Counter()
    for p in primes_through(127)[1:]:
        for m in (4, 8):
            for n in range(3*m+1, 4*m, 2):
                shifts = [n*i//m for i in range(9)]
                inverse = [pow(2, -s, p) for s in shifts]
                for residue in range(1, p):
                    y = [centered(residue*v, p) << s for v, s in zip(inverse, shifts)]
                    assert all(x % p == residue for x in y)
                    counts["runs"] += 1
                    condensation(y, p, counts)
                    if y[0]*y[2] == y[1]**2 and all(y[i]*y[0] == y[i-1]*y[1] for i in range(2, 9)):
                        companion(y, 1, 8, counts)
    for p in (3, 5, 17):
        for r in range(1, 5):
            roots = [1+p*(j+1) for j in range(r)]
            y = [sum((p*j+1)*v**i for j, v in enumerate(roots)) for i in range(16)]
            condensation(y, p, counts)
            companion(y, r, 8, counts)
    print("modular runs and planted matrices", dict(counts))


def plateaux():
    counts = Counter()
    for p in primes_through(31)[1:]:
        for m, k in product((4, 8), (1, 4)):
            for n in range(3*m+1, 4*m, 2):
                c = k << n
                for t, h in product(range(m), range(1, m//2)):
                    wrap, u = divmod(t+h, m)
                    weight = k**wrap << (n*(t+h)//m-n*t//m)
                    b = centered(-pow(weight, -1, p), p)
                    assert (1+b*weight) % p == 0
                    terms = ((t, 1 << (n*t//m)), (u, b << (n*u//m)))
                    jumps = [0]*m
                    for (i, x), (j, y) in product(terms, repeat=2):
                        q, slot = divmod(i+j, m)
                        jumps[slot] += 2*k*x*y*pow(c, -q, p)
                    value = 0
                    expected = 2*k*pow(2, 2*(n*t//m), p) % p
                    for offset in range(m):
                        q, slot = divmod(2*t+offset, m)
                        value = (value+jumps[slot]*pow(c, q, p)) % p
                        if offset < 2*h:
                            assert value == (expected if offset < h else -expected % p)
                        else:
                            assert not value
                    counts["wrap" if wrap else "ordinary"] += 1
                    counts["crossed square seam"] += 2*t % m+2*h >= m
    print("binomial gap controls", dict(counts))


if __name__ == "__main__":
    bounds()
    controls()
    plateaux()
