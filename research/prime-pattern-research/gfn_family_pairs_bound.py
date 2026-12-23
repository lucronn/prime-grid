"""Independent Gaussian controls and physical constants for shared squares."""

from collections import Counter, defaultdict
from itertools import product
from math import gcd, prod

from gfn_discovery_parity_grid import HIGH, LOW, N, VARIABLE
from gfn_family_power import CORE, LINE
from gfn_family_triples import sparse, square


def physical():
    assert N == 2**21 and 2**158 < LOW < HIGH < 2**159
    assert LOW > 638 * 2**149
    fields = [q for q in VARIABLE if CORE % q == 0]
    assert len(fields) == 5 and prod(fields) == CORE and min(fields) > 3
    assert len(LINE) == 13 and all(LOW <= d*CORE <= HIGH for d in LINE)
    # Bounds after clearing positive denominators.
    c = LOW
    assert (4 + 540*N)*c*c < (c-1)**2 * 2**31
    assert (1 + 3*N)*c*c < (c-1)**2 * (3*N + 2)
    assert 2*(3*N+1) + 1 < 2**24
    s = 2**149
    assert 2*638*s < 639*(2*s-2)
    assert 638*s + 638 < 639*s and 638*s + 3 < 2*458*s
    assert 3*180*N*1636**2 < 2**52 < 2*s - 2
    assert 3**32 > N*638**2 and 2**32 > 33*638**2
    assert 2*638 + 1 < 2**11 and 3*180 < 2**10
    # 1 + (160/22 + 1 + (41.5+10)/2)N < 35N.
    assert 44 + (320 + 44 + 1133)*N < 44*35*N
    assert 32 + 35 + 11 == 78 and (160+10)//2 + 11 == 96
    assert 24 + 5 + 11 == 40
    exponent = 96*N + 1 + 29 + 6 + 22 - 149*(N-4)
    assert exponent == -111_148_402

    # The earlier physical counterexample has V nonzero, even with b=1.
    i, j = 500, 490
    assert LOW < j*CORE < i*CORE < HIGH
    m = N//4
    x = {0: 1, m-1: 350*CORE, 3*m-1: -350*CORE}
    z = {0: 990, m: 700, 3*m: -700}
    left = sparse([(k, (i-j)*CORE*v) for k, v in z.items()] +
                  [(k, -(i-j)*v) for k, v in square(x, 1).items()])
    v = sparse([(-1, j-i)])
    assert left == sparse((k+r+t, coeff*u*w) for k, coeff in v.items()
                          for r, u in [(0, -i*CORE), (1, 1)]
                          for t, w in [(0, -j*CORE), (1, 1)])
    print("Physical core, line size, V, union exponent", fields, len(LINE), v, exponent)


def difference(x, y):
    return x[0] - y[0], x[1] - y[1]


def scale(n, x):
    return n*x[0], n*x[1]


def mul(x, y):
    return x[0]*y[0] - x[1]*y[1], x[0]*y[1] + x[1]*y[0]


def norm(x):
    return x[0]**2 + x[1]**2


def conjugate(x):
    return x[0], -x[1]


def divide(x, y):
    p, q = mul(x, conjugate(y))
    n = norm(y)
    assert p % n == q % n == 0
    return p//n, q//n


def evaluate(x, base):
    return (x[0] + base*x[1]) % (base*base + 1)


def root_counts(theta, coefficient):
    """All Gaussian residue classes, including repeated prime factors of theta."""
    n = norm(theta)
    g = gcd(*theta)

    def signature(x):
        p, q = mul(x, conjugate(theta))
        return p % n, q % n

    # The vertical projection has spacing g. Horizontal fibers have spacing n/g.
    residues = list(product(range(n//g), range(g)))
    assert len(set(map(signature, residues))) == n
    counts = Counter(signature(mul(coefficient, mul(x, x))) for x in residues)
    assert counts[0, 0]**2 <= n*norm(coefficient)
    assert max(counts.values())**2 <= 4*n*norm(coefficient)
    return counts, signature


def gaussian():
    # Find transitions by evaluating the two physical updates directly.
    # Recover the carries afterwards and check the eliminated equation.
    s = 5
    rotations = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    totals = Counter()
    for j, i in [(2, 4), (4, 2), (4, 8), (8, 4), (4, 10)]:
        cj, ci = j*s, i*s
        dj, di = (-cj, 1), (-ci, 1)
        assert gcd(norm(dj), norm(di)) == 1
        c = min(cj, ci)
        box = list(product(range(-c, c+1), repeat=2))
        outputs = defaultdict(list)
        for z in box:
            outputs[evaluate(z, cj), evaluate(z, ci)].append(z)
        for b, a in product(rotations, (1, 3)):
            theta = difference(mul(b, dj), di)
            coefficient = (0, a*(i-j))
            counts, signature = root_counts(theta, coefficient)
            totals['residue classes'] += sum(counts.values())
            undo = pow(evaluate(b, ci), -1, norm(di))
            for x in box:
                target = (a*j*evaluate(x, cj)**2 % norm(dj),
                          a*i*evaluate(x, ci)**2 * undo % norm(di))
                for z in outputs.get(target, ()):
                    if x == (0, 0) or z == (0, 0):
                        continue
                    square_term = mul((0, a), mul(x, x))
                    qj = divide(difference(scale(s, z), square_term), dj)
                    qi = divide(difference(scale(s, mul(b, z)), square_term), di)
                    v = divide(difference(qi, qj), (s, 0))
                    rhs = mul(mul(di, dj), v)
                    assert difference(mul(theta, z), scale(i-j, square_term)) == rhs
                    assert counts[signature(scale(-1, rhs))] > 0
                    totals['aligned' if b == (1, 0) else 'rotated'] += 1
                    totals['V zero' if v == (0, 0) else 'V nonzero'] += 1
    assert all(totals[k] for k in ('aligned', 'rotated', 'V zero', 'V nonzero'))
    print("Gaussian controls", dict(totals))


def sign_check():
    # Sample both extreme differences and both orders of the pair.
    cases = 0
    for i, j in [(458, 638), (638, 458), (490, 500), (500, 490)]:
        delta = i-j
        for x in range(-638, 639):
            # |y| <= (638 + min(i,j))/j < 3.
            for y in (-2, -1, 1, 2):
                if abs(x - j*y) <= min(i, j):
                    assert delta * (abs(x + delta*y) - abs(x)) > 0
                    cases += 1
    print("Strict coordinate inequalities", cases)


if __name__ == '__main__':
    physical()
    gaussian()
    sign_check()
