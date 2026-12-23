"""CM path certificates for the positive offsets in the grid neighborhood."""

from collections import Counter, defaultdict
from functools import cache
from math import gcd, prod

from flint import ctx, fmpz, fmpz_poly, fq_default_ctx, fq_default_poly_ctx, nmod_poly
from proth_binary_interval import LIMIT, POWER, odd_lcm


def smooth_parts():
    """Find every possible valuation increase for q +/- 1 at primes <= LIMIT."""
    L = odd_lcm(LIMIT)
    while L % 3 == 0:
        L //= 3

    def residue(modulus):
        return int(L % modulus)**2 * pow(2, POWER, modulus) % modulus

    exceptional = set()
    for a in range(1, 17):
        for shift in (-1, 1):
            for factor, exponent in fmpz(3**a + shift).factor():
                p = int(factor)
                if p > 3 and p**(exponent+1) > LIMIT:
                    assert exponent == 1
                    exceptional.add((p, 3**a + shift))
    print("Possible extra odd factors apart from 3", sorted(exceptional))
    for p, delta in sorted(exceptional):
        y = residue(p**3)
        for label in range(p, LIMIT+1, p):
            if label % 6 == 5:
                assert (y + label*delta) % p**3
                assert (y - label*delta) % p**3
    modulus = 3**40
    y = residue(modulus)
    best = []
    for a in range(1, 17):
        for sign in (-1, 1):
            c = sign*3**a
            root = (-y * pow(c-1, -1, modulus)) % modulus
            for e in range(40, 0, -1):
                A = root % 3**e
                if A % 2 == 0:
                    A += 3**e
                if A <= LIMIT:
                    assert A % 6 == 5 and e < 40
                    assert (y+A*(c-1)) % 3**e == 0
                    assert (y+A*(c-1)) % 3**(e+1) != 0
                    best.append((abs(c-1)*3**e, a, sign, e, A))
                    break
    assert len(best) == 32
    print("Largest 3-adic order", max(row[3] for row in best))
    print("Maximum smooth part, a, sign, 3-adic order, A", max(best))


@cache
def hilbert(g, k):
    return list(map(int, fmpz_poly.hilbert_class_poly(-4*g*4**k)))


def phi2(x, y):
    return (x**3 + y**3 - x*x*y*y + 1488*x*y*(x+y) - 162000*(x*x+y*y)
            + 40773375*x*y + 8748000000*(x+y) - 157464000000000)


def trace_norm(z):
    return z**3 + 36*z*z - 1916*z - 50976, (z+54)*(z+246)**3


def evaluate(coefficients, x, modulus):
    result = 0*x
    for value in reversed(coefficients):
        result = (result*x + value) % modulus
    return result


def verify(n, d, odd, k, witness):
    """Check the small starting class polynomials and all edges over Z/n."""
    z, rows = witness
    assert len(rows) == k+1 and k >= 1
    g = 3*d if odd else d
    x = nmod_poly([0, 1], n)
    if odd:
        s, t = trace_norm(z)
        assert gcd(s*s-4*t, n) == 1
        modulus = x*x - s*x + t
    else:
        modulus = x
    nodes = [nmod_poly(row, n) % modulus for row in rows]
    if odd:
        assert nodes[-1] == x
    for i in (0, 1):
        assert not evaluate(hilbert(g, i), nodes[i], modulus)
    for i in range(1, k+1):
        assert not phi2(nodes[i-1], nodes[i]) % modulus
        if i >= 2:
            a, b = map(int, ((nodes[i] - nodes[i-2])[j] for j in range(2)))
            norm = a*a + s*a*b + t*b*b if odd else a
            assert gcd(norm, n) == 1


def pair_parameter(p, s, t):
    z = nmod_poly([0, 1], p)
    first, second = trace_norm(z)
    return (first-s).gcd(second-t).roots()


def generate(p, d, odd, k):
    """Use exact class polynomials at scaled sizes to construct a path."""
    g = 3*d if odd else d
    field = fq_default_ctx(p, 2, 'w')
    polys = fq_default_poly_ctx(field)
    layers = [polys(hilbert(g, i)) for i in range(k+1)]
    end = layers[-1].roots()[0][0]
    conjugate = end.frobenius()
    z = 0
    if odd:
        assert conjugate != end
        s = int((end+conjugate).polynomial()[0])
        t = int((end*conjugate).polynomial()[0])
        z = int(pair_parameter(p, s, t)[0][0])
    else:
        assert conjugate == end
    path = [end]
    for layer in reversed(layers[:-1]):
        edges = phi2(polys(path[-1]), polys.gen())
        parent = edges.gcd(layer)
        assert parent.degree() == 1
        path.append(-parent[0]/parent[1])
    rows = []
    for node in reversed(path):
        slope = (node-node.frobenius())/(end-conjugate) if odd else field(0)
        intercept = node-slope*end
        rows.append([int(intercept.polynomial()[0]), int(slope.polynomial()[0])])
    return z, rows


def has_endpoint(p, d, odd, k):
    """Test all permitted endpoints by eliminating the quadratic variable."""
    if not odd:
        return bool(nmod_poly(hilbert(d, k), p).roots())
    z = nmod_poly([0, 1], p)
    s, t = trace_norm(z)
    a, b = 0*z, 0*z
    for coefficient in reversed(hilbert(3*d, k)):
        a, b = coefficient-t*b, a+s*b
    return any((int(s(r))**2-4*int(t(r))) % p for r, _ in a.gcd(b).roots())


def batch(entries):
    """Combine witnesses for coprime moduli. Keep all coefficients in CRT form."""
    n = prod(p for p, _ in entries)
    weights = [n//p*pow(n//p, -1, p) for p, _ in entries]
    def combine(values):
        return sum(w*v for w, v in zip(weights, values)) % n
    z = combine(z for _, (z, _) in entries)
    paths = [rows for _, (_, rows) in entries]
    rows = [[combine(column) for column in zip(*layer)] for layer in zip(*paths)]
    return n, (z, rows)


def exercise():
    totals = Counter()
    offsets = set()
    for d, k in ((10, 2), (10, 3), (10, 4), (58, 4)):
        for r in (1, 5, 7, 11):
            base = d*(r << k)**2
            groups = defaultdict(list)
            for a in range(1, 17):
                n = base + 3**a
                if n >= (d*4**k)**2:
                    continue
                offsets.add(a)
                odd = a % 2
                prime = bool(fmpz(n).is_prime())
                if not prime:
                    p = int(fmpz(n).factor()[0][0])
                    assert p <= d*4**k and not has_endpoint(p, d, odd, k)
                    totals[odd, "composite"] += 1
                    continue
                assert has_endpoint(n, d, odd, k)
                witness = generate(n, d, odd, k)
                verify(n, d, odd, k, witness)
                totals[odd, "prime"] += 1
                groups[odd].append((n, witness))
            for odd, group in groups.items():
                if len(group) < 2:
                    continue
                n, witness = batch(group[:2])
                verify(n, d, odd, k, witness)
                totals[odd, "CRT pairs"] += 1
                print("Shared equations", d, k, r, odd, [p for p, _ in group[:2]])
    assert len(offsets) == 16
    print("Counts by parity", dict(totals))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Verification requires assertions")
    ctx.threads = 1
    smooth_parts()
    exercise()
