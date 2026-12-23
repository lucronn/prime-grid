"""Rational four-branch dihedral quintics and Frobenius on primitive fibers."""

from collections import Counter
from math import isqrt

from flint import fmpz_poly, fq_default_ctx, nmod_poly


X = fmpz_poly([0, 1])
F = (25, -32)
G = (-695, -2)
R = (X*(X**2+10*X+16)**2, (X**2-20*X+64)**2)
S = (X*(X**2-50*X+20)**2, (5*X**2+25*X+1)**2)
TYPES = {(1, 1, 1, 1, 1): "identity", (1, 2, 2): "reflection", (5,): "cycle"}


def cubic(curve):
    a, d = curve
    return 4*X**3+a*X**2+4*d*X


def derivative_check(mapping, source, target, multiplier, linear, denominator):
    p, q = mapping
    a, d = target
    assert p.degree() == 5 and q.degree() == 4 and p.gcd(q).degree() == 0
    jacobian = p.derivative()*q-p*q.derivative()
    assert jacobian.degree() == 8 and jacobian.gcd(jacobian.derivative()).degree() == 0
    assert cubic(source)*jacobian**2 == multiplier*q*(4*p**3+a*p**2*q+4*d*p*q**2)
    # The simple preimages are 0, infinity and the nonzero source roots.
    quadratic = cubic(source)//X
    assert p[0] == 0 and q[0] != 0 and q.gcd(quadratic).degree() == 0
    assert (denominator*p-linear*q) % quadratic == 0
    assert cubic(source).gcd(cubic(source).derivative()).degree() == 0
    assert cubic(source).gcd(jacobian).degree() == 0
    # Translation by (0, 0) is x -> d/x on each curve.
    swap = (fmpz_poly([source[1]]), X)
    assert pullback(p, swap, 5)*p == target[1]*q*pullback(q, swap, 5)


def doubling(curve):
    return (X**2-curve[1])**2, cubic(curve)


def add_adjacent(left, right, d):
    # The arguments differ by the original point with abscissa X.
    a, b = left
    c, e = right
    return (a*c-d*b*e)**2, X*(a*e-b*c)**2


def pullback(poly, mapping, degree):
    p, q = mapping
    return sum(poly[i]*p**i*q**(degree-i) for i in range(poly.degree()+1))


def compose(outer, inner):
    return tuple(pullback(poly, inner, outer[0].degree()) for poly in outer)


def multiplication_check(mapping, dual, curve):
    twice = doubling(curve)
    fourth_p, fourth_q = compose(twice, twice)
    factors = (fourth_p-X*fourth_q).factor()[1]
    poles = [f for f, _ in factors if f.degree() <= 2]
    assert len(poles) in (1, 2)
    kernel = poles[0] if len(poles) == 1 else poles[0]*poles[1]
    assert kernel**2 == mapping[1]
    triple = add_adjacent((X, fmpz_poly([1])), twice, curve[1])
    five_p, five_q = add_adjacent(twice, triple, curve[1])
    a, b = compose(dual, mapping)
    assert a*five_q == b*five_p and a.degree() == 25 and a.gcd(b).degree() == 0


def fields(family, size, split):
    count = 0
    for k in range(1, 41):
        if family == "trace" and k % 2 == 0:
            continue
        q = size*k+1 if family == "trace" else 2*size*k-1
        if q in (2, 3, 5, 11) or (q % 5 in (1, 4)) != split:
            continue
        if any(q % p == 0 for p in range(2, isqrt(q)+1)):
            continue
        yield q
        count += 1
        if count == 2:
            break


def reduce_map(mapping, q):
    return tuple(nmod_poly([int(c) for c in poly.coeffs()], q) for poly in mapping)


def images(q, family, mapping, target):
    p, b = reduce_map(mapping, q)
    assert p.gcd(b).degree() == 0
    assert (target[0]**2-64*target[1]) % q
    yield "plain", p, b
    s = next((i for i in range(1, q) if (i*i-target[1]) % q == 0), None)
    if s:
        if family == "trace":
            yield "symmetric", p-s*b, p+s*b
        else:
            yield "symmetric", p, s*b


def direct_counts(q, size, p, b):
    field = fq_default_ctx(q, 2, "a")
    generator = field.gen()
    counts = Counter()

    def evaluate(poly, x):
        result = field(0)
        for coefficient in reversed(poly.coeffs()):
            result = result*x+int(coefficient)
        return result

    for i in range(q):
        for j in range(q):
            x = i+j*generator
            denominator = evaluate(b, x)
            if denominator == field(0):
                continue
            value = evaluate(p, x)/denominator
            if value**size == field(-1):
                conjugate = value.frobenius()
                counts[-int(value+conjugate) % q, int(value*conjugate)] += 1
    return counts


def fibers(q, size, p, b, direct):
    variable = nmod_poly([0, 1], q)
    pairs = (variable**size+1).factor()[1]
    assert len(pairs) == size//2
    counts = Counter()
    for pair, multiplicity in pairs:
        assert multiplicity == 1 and pair.degree() == 2
        linear, constant = int(pair[1]), int(pair[0])
        norm = p**2+linear*p*b+constant*b**2
        assert norm.degree() == 10
        factors = norm.factor()[1]
        assert all(f.degree() % 2 == 0 for f, _ in factors)
        if direct is not None:
            points = sum(f.degree() for f, _ in factors if f.degree() == 2)
            assert direct[linear, constant] == points
        if any(e > 1 for _, e in factors):
            assert sorted((f.degree()//2, e) for f, e in factors) in (
                [(1, 1), (1, 2), (1, 2)], [(1, 1), (2, 2)])
            counts["ramified"] += 2
        else:
            degrees = tuple(sorted(f.degree()//2 for f, _ in factors))
            counts[TYPES[degrees]] += 2
    assert sum(counts.values()) == size
    return counts


def replay():
    totals = {}
    for family in ("trace", "torus"):
        cases = [(size, split, q) for size in (8, 16, 32, 64)
                 for split in (True, False) for q in fields(family, size, split)]
        print(family, [(size, q) for size, _, q in cases])
        minimum = min(q for _, _, q in cases)
        for size, split, q in cases:
            for name, mapping, target in (("R", R, G), ("S", S, F)):
                for mode, p, b in images(q, family, mapping, target):
                    direct = direct_counts(q, size, p, b) if q == minimum else None
                    counts = fibers(q, size, p, b, direct)
                    key = (family, name, mode, split)
                    total = totals.setdefault(key, Counter())
                    total.update(counts)
                    total["panels"] += 1
                    total["direct"] += size if direct is not None else 0
                    if mode == "symmetric":
                        if name == "S" and not split:
                            assert counts["reflection"]+counts["ramified"] == size
                        else:
                            assert not counts["reflection"]
    for key, counts in sorted(totals.items()):
        print(key, dict(counts))
    assert sum(c["panels"] for c in totals.values()) == 96
    assert sum(c["direct"] for c in totals.values()) == 112
    for name in ("R", "S"):
        assert sum(c["cycle"] for key, c in totals.items() if key[1:3] == (name, "plain"))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all composition and factor assertions")
    derivative_check(R, F, G, 1, 121*X+1160, 9)
    derivative_check(S, G, F, 25, 9*X-1160, 121)
    multiplication_check(R, S, F)
    multiplication_check(S, R, G)
    replay()
