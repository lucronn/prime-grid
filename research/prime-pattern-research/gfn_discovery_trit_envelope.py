"""Uniform finite-segment cube bounds for independent midpoint coordinates."""

from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial, prod

from gfn_discovery_trit_guard import DRAW, N, pairings, triple_count


STATES = N + 683
WIDTH = F(43, 10)
EXPONENT = 56


def sparse_moments(n, m):
    """Upper moments for distinct triples after symmetric convex comparison."""
    total = triple_count(n)
    weight = F(8, 27)
    pair = min(1, weight**3 + F(9*m, n-2))
    free = min(n, n*weight + 3*m)
    components = [0, pair]
    for r in range(2, m+1):
        components.append(F(pairings(6*r)*free**(r+1), 6**(2*r)*total**r))
    upper = [F(1)]
    for j in range(1, m+1):
        upper.append(sum(comb(2*j-1, 2*r-1)*components[r]*upper[j-r]
                         for r in range(1, j+1)))
    return upper


def multiply(a, b):
    n = len(a)
    result = [0]*n
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            wraps, row = divmod(i+j, n)
            result[row] += (-1)**wraps*x*y
    return result


def short_moments():
    """Exhaust two unequal Bernoulli product laws and their symmetric majorants."""
    scale = 8
    for n in (4, 8):
        means = [1, 2, 5, 3, 7, 6, 4, 1][:n]
        endpoints = [[(p, scale-p), (p-scale, p)] for p in means]
        symmetric = []
        for p in means:
            a, b = max(p, scale-p), min(p, scale-p)
            symmetric.append([(a, b), (-a, b), (0, scale-2*b)])
        triples = []
        for i, j, k in combinations(range(n), 3):
            wraps, row = divmod(i+j+k, n)
            triples.append((i, j, k, row, (-1)**wraps))

        repeated = {}
        moments = []
        for law in (endpoints, symmetric):
            sums = [[0]*5 for _ in range(n)]
            for draw in product(*law):
                z, masses = zip(*draw)
                mass = prod(masses)
                distinct = [0]*n
                for i, j, k, row, sign in triples:
                    distinct[row] += sign*z[i]*z[j]*z[k]
                if law is endpoints:
                    cube = multiply(multiply(z, z), z)
                    repeated[z] = [c-6*u for c, u in zip(cube, distinct)]
                for row, value in enumerate(distinct):
                    for j in range(1, 5):
                        sums[row][j] += mass*value**(2*j)
            moments.append(sums)

        for z, values in repeated.items():
            for i, p in enumerate(means):
                other = z[:i] + (2*p-scale-z[i],) + z[i+1:]
                assert max(abs(a-b) for a, b in zip(values, repeated[other])) <= 6*scale**3
        upper = sparse_moments(n, 4)
        for row, symmetric_row in zip(*moments):
            for j in range(1, 5):
                norm = scale**n * (triple_count(n)*scale**6)**j
                assert row[j] <= symmetric_row[j] <= upper[j]*norm
        print("Length, exact product laws checked, repeated vectors", n, 2, len(repeated))


def short_rounding():
    """Enumerate every attainable adaptive choice for four toy coordinates."""
    bins = 4
    scale = 4*bins
    radix = 32
    fractions = (0, 3, 6, 13)
    n = len(fractions)
    checked = 0
    totals = [0]*n
    for draws in product(range(bins), repeat=n):
        choices = []
        z = []
        active = 0
        for i, (r, j) in enumerate(zip(fractions, draws)):
            boundary = bins-1-r//4
            active += j == boundary
            rho = (scale//2)*((j >= boundary) + (j > boundary))
            z.append(4*(r//4)+2 - rho)
            totals[i] += z[-1]
            # The two extreme test errors are ±1.5/scale, strictly inside ±2/scale.
            floors = {(2*(r+4*j+2)+error)//(2*scale) for error in (-3, 0, 3)}
            assert all(abs(scale*f-rho) <= (scale//2)*(j == boundary) for f in floors)
            choices.append([r-scale*f for f in floors])
        square = multiply(z, z)
        cube = multiply(square, z)
        for w in product(*choices):
            x = [radix*u - (w[i-1] if i else -w[-1]) for i, u in enumerate(w)]
            delta = [u-radix*v for u, v in zip(x, z)]
            norm = sum(map(abs, delta))
            assert max(map(abs, delta)) <= radix*scale
            assert norm <= (F(n, 2*bins) + F(active, 2) + 1)*radix*scale
            actual = multiply(multiply(x, x), x)
            difference = max(abs(u-radix**3*v) for u, v in zip(actual, cube))
            assert difference <= 3*norm*max(map(abs, square))*radix**2 + 4*norm**2*radix*scale
            checked += 1
    assert totals == [0]*n and checked == 500
    print("Adaptive toy recodings", checked)


def physical(n, k, m, square, repeated, limit, budget):
    e_lo, e_hi = F(271828, 100000), F(2718282, 1000000)
    partial = sum(F(1, factorial(i)) for i in range(11))
    assert e_lo < partial < partial + F(12, 11*factorial(11)) < e_hi
    mu = n//DRAW
    assert n == mu*DRAW and k > mu
    ambiguity = STATES*e_hi**(k-mu)*F(mu, k)**k
    tail = 2*STATES*n/e_lo**EXPONENT
    excess = square-2
    assert excess**2 >= EXPONENT*(F(n, 4) + F(4*excess, 3))
    assert (repeated-1)**2 >= 18*n*EXPONENT
    moment = sparse_moments(n, m)[m]
    distinct = STATES*n*moment*F(36*triple_count(n), (WIDTH*n)**2)**m
    risk = ambiguity + 2*tail + distinct
    h = 1 + F(k+mu, 2)
    coefficient = WIDTH + (repeated + 3*h*square + 4*h*h)/n
    assert coefficient < limit and risk < budget < F(2, 10**11)
    print("Length, moment order, upper moment, h, coefficient",
          n, 2*m, float(moment), h, float(coefficient))
    print("Ambiguity, each concentration tail, distinct, total, original segment",
          float(ambiguity), float(tail), float(distinct), float(risk),
          float(risk*(n+683)/STATES))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    short_moments()
    short_rounding()
    physical(N, 440, 53, 5496, 45979, F(7299, 1000), F(1083, 10**14))
    physical(N//2, 278, 50, 3909, 32512, F(6772, 1000), F(1559, 10**14))
