"""Root-free primitive selector for a short sign prefix and a long plus suffix."""

from itertools import product
from math import gcd, isqrt
from pathlib import Path
import json
import sys


START = (1, 1, 1, 1)
PLUS = ((1, 0, 2, 2), (1, 0, -2, 2), (1, 0, 0, -2), (0, 1, 0, 0))
METRIC = (1, 1, 2, 4)
BITS = 128
SCALE = 1 << BITS
WIDTH = 12
LIMIT = 1 << 20


def signs(word):
    return "".join("+" if s == 1 else "-" for s in word)


def step(v, s):
    a, b, c, d = v
    return a+2*s*d, a-2*s*d, b, c


def state(word):
    vector = START
    for s in word:
        vector = step(vector, s)
    return vector


def S(v):
    a, b, c, d = v
    return a+b+2*c+4*d, a+b+2*c-4*d, a+b-2*c, a-b


def inner(v, w):
    return sum(a*b*q for a, b, q in zip(v, w, METRIC))


def determinant(v):
    a, b, c, d = v
    u = a+c
    w = b-c+2*d
    value = abs(u*u-2*u*w-w*w)
    return value//(value & -value) if value else 0


def apply(matrix, v):
    return tuple(sum(a*b for a, b in zip(row, v)) for row in matrix)


def starting_vectors(v):
    first = apply(PLUS, v)
    return v, first, apply(PLUS, first)


def initial_indices(v):
    return tuple(inner(S(v), a)//8 for a in starting_vectors(v))


def coefficients(j, modulus):
    """z^j in the cubic quotient, with z represented by the two-step matrix."""
    a, b, c = 1, 0, 0
    for digit in bin(j)[2:]:
        a, b, c = (a*a + 16*b*c - 8*c*c, 2*a*b + 4*b*c + 6*c*c,
                   b*b + 2*a*c - 2*b*c + 3*c*c)
        if digit == "1":
            a, b, c = 8*c, a+2*c, b-c
        a, b, c = a % modulus, b % modulus, c % modulus
    return a, b, c


def select(v, r, j):
    delta = determinant(v)
    if delta == 1:
        return 1
    if delta == 0:
        return None
    weights = coefficients(j, delta)
    multiplied = apply(tuple(zip(*starting_vectors(v))), weights)
    transform = S(v)
    x = inner(transform, multiplied)*pow(8, -1, delta) % delta
    return gcd(delta, *(a*(1 << (r+3))-x*b for a, b in zip(multiplied, transform)))


def scaled_matrix(j):
    """Return 2^128 times the orthogonal power, with certified norm error."""
    matrix = tuple(tuple(SCALE*int(i == k) for k in range(4)) for i in range(4))
    error = 0
    for bit in bin(j)[2:]:
        columns = tuple(zip(*matrix))
        matrix = tuple(tuple(a//SCALE for a in apply(columns, row)) for row in matrix)
        error = 3*error + 8
        if bit == "1":
            columns = tuple(zip(*matrix))
            matrix = tuple(tuple(a//2 for a in apply(columns, row)) for row in PLUS)
            error += 8
    assert 3*error < 1 << (BITS-64)
    return matrix


def normalized_index(matrix, v, r):
    # Approximate X/2^h in units of 2^-128.
    return inner(S(v), apply(matrix, v)) // (1 << (r+3))


def log2_ten():
    """Bound log2(10) by positive rational series for log(5/4) and log 2."""
    from fractions import Fraction

    def log_pair(d):
        terms = 24
        lower = sum(Fraction(2, (2*i+1)*d**(2*i+1)) for i in range(terms))
        return lower, lower + Fraction(2, (2*terms+1)*d**(2*terms+1)) / (1-Fraction(1, d*d))

    low2, high2 = log_pair(3)
    low5, high5 = log_pair(9)
    return 3 + low5/high2, 3 + high5/low2


def primes(limit):
    live = bytearray([1]) * (limit+1)
    for q in range(2, isqrt(limit)+1):
        if live[q]:
            live[q*q::q] = bytes((limit-q*q)//q+1)
    return [q for q in range(3, limit+1, 2) if live[q]]


def sieve(items, h, r, trial):
    survivors = items
    checks = 0
    p = 2*h+3
    for q in trial:
        if q % 8 not in (1, 7):
            continue
        a, b, c = coefficients(h-r, q)
        target = pow(2, p, q)
        checks += 1
        survivors = [row for row in survivors
                     if ((a*row[1]+b*row[2]+c*row[3])**2-target) % q]
    return survivors, checks

def small_checks():
    checks = degenerate = 0
    for r in range(2, 9):
        for word in product((-1, 1), repeat=r):
            v = state(word)
            for j in (0, 1, 2, 5, 11, 24):
                full = state(word + (1,)*(2*j) + word[::-1])
                x, b, c, d = full
                assert sum(a*t for a, t in zip(coefficients(j, 65537), initial_indices(v))) % 65537 == x % 65537
                g = select(v, r, j)
                if g is None:
                    assert b == d == -c and ((1 << (2*(r+j)+3))-x*x) == 7*b*b
                    degenerate += 1
                else:
                    assert g == gcd(b, c, d)
                    checks += 1
                if j == 24:
                    scaled = normalized_index(scaled_matrix(j), v, r)
                    assert abs(scaled - (x << (BITS-r-j))) < 1 << (BITS-64)
    return dict(gcds=checks, degenerate=degenerate)


def large(h, digits, trial):
    r = WIDTH
    j = h-r
    matrix = scaled_matrix(j)
    lower, upper = log2_ten()
    assert (digits-2)*upper < 2*h-1 and (digits*lower) > 2*h+3
    primitive = degenerate = uniform = 0
    eligible = []
    for word in product((-1, 1), repeat=r):
        v = state(word)
        g = select(v, r, j)
        if g is None:
            assert word == (-1, -1) + (1,)*(r-2)
            # The final triple is (-s,s,-s). Check |s|>1 by one residue.
            middle = state((-1, -1))
            weights = coefficients(h-2, 65537)
            a, b, c, d = apply(tuple(zip(*starting_vectors(middle))), weights)
            assert (a+2*d) % 65537 not in (1, 65536)
            degenerate += 1
        if g == 1:
            primitive += 1
        if determinant(v) == 1:
            uniform += 1
            x = normalized_index(matrix, v, r)
            if (abs(x) + (1 << (BITS-64)) + 1)**2 <= 3*SCALE**2:
                eligible.append((signs(word), *initial_indices(v), x))

    survivors, tested = sieve(eligible, h, r, trial)
    # Disjoint scaled intervals certify distinct absolute indices.
    intervals = sorted(abs(row[-1]) for row in survivors)
    assert all(b-a > 1 << (BITS-62) for a, b in zip(intervals, intervals[1:]))
    chosen = []
    for prefix, x0, x1, x2, x in survivors:
        chosen.append(dict(prefix=prefix, initial=[x0, x1, x2],
                           scaled_floor=x, approximate_ratio=round(x/SCALE, 12)))
    return dict(h=h, p=2*h+3, digits=digits, prefix=r, suffix_plus=j,
                primitive=primitive, degenerate=degenerate, uniform=uniform,
                eligible=len(eligible), trial_limit=LIMIT, trial_primes=len(trial),
                evaluated_primes=tested, survivors=chosen)


def main():
    trial = primes(LIMIT)
    report = dict(small=small_checks(), runs=[
        large(166096402, 100000000, trial),
        large(166096404, 100000001, trial),
    ])
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as output:
            json.dump(report, output, indent=2)
            output.write("\n")
    assert report == json.loads(path.read_text())
    print(report["small"])
    for item in report["runs"]:
        print(item["p"], item["primitive"], item["eligible"], len(item["survivors"]))


if __name__ == "__main__":
    main()
