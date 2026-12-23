"""Limits and reduced tests for a constant-space projected Mersenne walk."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, lcm, log, sqrt

from flint import fmpz, nmod_mat, nmod_poly

from principal_coset_grid import clean_exponent
from principal_factor_trace import records

BUDGET = 3047
R = 2**50


def projected_bound():
    # Sufficient monotone inequalities for every r >= R and q/r > 2**29.
    d = 1
    while R - (2*d+2) > 18*d*(d+1)**2:
        d += 1
    d -= 1
    b, t = 2*d + 2, 3*d + 3
    assert b < 2**29 and 2*d*t < R and t < R
    assert R - b > 18*d*(d+1)**2
    assert R - (b + 2) <= 18*(d+1)*(d+2)**2
    print("Excluded degrees through", d, "minimum product depth", d.bit_length())


def auxiliary():
    """Construct a vanishing polynomial by elimination and check the actual zeros."""
    q, r = 601, 100
    assert fmpz(q).is_prime() and (q - 1) % r == 0
    b, c, t = 4, 25, 6
    assert b*r < q and c*b <= r and 2*b*c > c*t + t*(t-1)
    x = nmod_poly([0, 1], q)
    p, den = x+7, 2*x+3
    w = x*p*den
    width = c*t + t*(t-1)
    rows = [[] for _ in range(width)]
    terms = []
    for a, j, h in product(range(c), range(b), range(2)):
        n = a + r*j
        terms.append(x**n * p**(r*h) * den**(r*(1-h)))
        slope = n*p*den + r*h*x*(p.derivative()*den - p*den.derivative())
        part = nmod_poly([1], q)
        offset = 0
        for k in range(t):
            evaluated = x**a * part
            for i in range(c + 2*k):
                rows[offset+i].append(int(evaluated[i]))
            part = w*part.derivative() + (slope - k*w.derivative())*part
            offset += c + 2*k
        assert offset == width
    basis, nullity = nmod_mat(rows, q).nullspace()
    assert nullity > 0
    phi = sum(int(basis[i, 0])*f for i, f in enumerate(terms))
    assert not phi.is_zero() and phi.degree() <= c - 1 + r*b
    group = {pow(i, (q-1)//r, q) for i in range(1, q)}
    points = [i for i in group if den(i) and int(p(i)/den(i)) in group]
    assert 0 < len(points) <= phi.degree() // t < len(group)-2
    degree = phi.degree()
    for _ in range(t):
        assert all(phi(i) == 0 for i in points)
        phi = phi.derivative()
    print("Auxiliary nullity, degree, valid points, multiplicity", nullity, degree, len(points), t)


def projected_controls():
    """Floyd comparison with a stored orbit modulo a known proper factor."""
    checks = proper = 0
    for p, q in ((11, 89), (23, 47), (29, 1103), (37, 223), (41, 13367)):
        n = 2**p - 1
        assert n % q == 0 and fmpz(q).is_prime()
        e = 2*p
        r = (q-1)//e
        for c in (1, 3, 5, 7):
            def step(z, modulus):
                return pow(z+c, e, modulus)

            orbit = [pow(3, e, q)]
            slow = fast = pow(3, e, n)
            for j in range(1, r+2):
                slow = step(slow, n)
                fast = step(step(fast, n), n)
                orbit.append(step(orbit[-1], q))
                orbit.append(step(orbit[-1], q))
                assert slow % q == orbit[j] and fast % q == orbit[2*j]
                assert pow(orbit[j], r, q) in (0, 1)
                divisor = gcd(slow-fast, n)
                assert (divisor % q == 0) == (orbit[j] == orbit[2*j])
                checks += 1
                if divisor % q == 0:
                    proper += int(divisor < n)
                    break
            else:
                raise AssertionError("Floyd comparison failed")
    print("Floyd comparisons, first local meetings giving proper divisors", checks, proper)


def cheap_walk():
    """Replay a 64-square preperiod and as many fixed-start comparisons as fit."""
    rows = records()
    for cutoff in (1, 128, 256, 512, 1024):
        smooth = lcm(*range(1, cutoff+1))
        totals = Counter()
        extra = []
        for p, qs in rows.items():
            e = 2*p*clean_exponent(p, smooth)
            cap = (BUDGET - (e.bit_length() + e.bit_count() - 2) - 64) // 2
            assert cap > 0
            for q in qs:
                start = pow(3, e << 64, q)
                state = start
                totals["records"] += 1
                for j in range(1, cap + 1):
                    state = state*state % q
                    if start == state:
                        assert pow(3, (e << 64)*((1 << j) - 1), q) == 1
                        if start == 1:
                            totals["initial"] += 1
                        else:
                            extra.append((j, q.bit_length(), p))
                        break
        assert totals["records"] == 409
        print("Cutoff, initial, later, largest later factor bits",
              cutoff, totals["initial"], len(extra), max((t[1] for t in extra), default=0))


def budget():
    # Upper bounds at the measured budget, plus the usual 50% approximation.
    for cost in (1, 16, 30):
        steps = BUDGET // cost
        union = Fraction(steps*(steps+1), 2*R)
        print("Updates cost, count, collision bound", cost, steps, float(union))
    steps = sqrt(2*R*log(2))
    print("Approximate 50% steps, days with 30 products", steps, steps*30*0.0066899224/86400)
    print("Prime residual divisor sum ceiling", float(Fraction(BUDGET*(BUDGET+1), 100*R)))


if __name__ == "__main__":
    projected_bound()
    auxiliary()
    projected_controls()
    cheap_walk()
    budget()
