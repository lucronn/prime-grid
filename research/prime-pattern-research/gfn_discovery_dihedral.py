"""Check the four-branch degree-five obstruction on the two GFN grids."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import isqrt, prod

from flint import fmpz, fmpz_poly, fq_default_poly_ctx

from gfn_discovery_grid_fivecycle import branch_form
from structure import primes_through, progression_primes


def tensor_check():
    """Compare the switching trace with the two Fourier blocks retained."""
    labels = list(product(range(1, 5), repeat=2))
    squares = Counter()
    for a, c in labels:
        if a*c % 5 not in (1, 4):
            continue
        retained = {(i, j) for i, j in labels if (a*i-j)*(a*i+j) % 5 == 0}
        assert len(retained) == 8
        for b, d in product(range(5), repeat=2):
            permutation = [(a*(c*x+d)+b) % 5 for x in range(5)]
            fixed = sum(x == y for x, y in enumerate(permutation))
            epsilon = 1 if a*c % 5 == 1 else -1
            assert 2+2*epsilon-(fixed-1) == 5*(fixed == 0)
            squares[fixed] += 1
            phases = Counter()
            for i, j in labels:
                u, v = j*pow(a, -1, 5) % 5, i*pow(c, -1, 5) % 5
                assert ((i, j) in retained) == ((u, v) in retained)
                if (i, j) == (u, v):
                    assert (i, j) in retained
                    phases[(-u*b-v*d) % 5] += 1
            assert len({phases[k] for k in range(1, 5)}) == 1
            assert phases[0]-phases[1] == fixed-1
        for r, s in ((1, -1), (-1, 1), (-1, -1)):
            moved = {(i*r % 5, j*s % 5) for i, j in retained}
            assert moved == retained
            assert not any((i*r % 5, j*s % 5) == (i, j) for i, j in retained)
    print("Switching permutations by fixed points on first fiber", dict(squares))


def quartic(points, q):
    """Coefficients of the homogeneous quartic, by increasing first-variable degree."""
    a, b, c, d = points
    if d == q:  # infinity
        return (-a*b*c % q, (a*b+b*c+c*a) % q, -(a+b+c) % q, 1, 0)
    return (a*b*c*d % q, -(a*b*(c+d)+c*d*(a+b)) % q,
            (a*b+c*d+(a+b)*(c+d)) % q, -sum(points) % q, 1)


def symmetric_checks():
    counts = Counter()
    partitions = {frozenset((frozenset((0, j)), frozenset(set(range(4))-{0, j})))
                  for j in range(1, 4)}
    for q in (13, 17, 29, 41):
        negate = [(-x) % q for x in range(q)]+[q]
        invert = [q]+[pow(x, -1, q) for x in range(1, q)]+[0]
        for points in combinations(range(q+1), 4):
            polynomial = quartic(points, q)
            negative = tuple(-u % q for u in polynomial)
            signs = tuple((-u if j % 2 else u) % q for j, u in enumerate(polynomial))
            symmetric = True
            for op, other in ((negate, signs), (invert, polynomial[::-1])):
                stable = all(op[x] in points for x in points)
                assert stable == (other in (polynomial, negative))
                symmetric &= stable
            counts["sets"] += 1
            if not symmetric:
                continue
            x = points[0]
            orbit = {x, negate[x], invert[x], negate[invert[x]]}
            if len(orbit) == 2:
                assert all(v in (0, q) or pow(v, 4, q) == 1 for v in points)
                counts["exceptional"] += 1
                continue
            assert orbit == set(points)
            counts["regular"] += 1
            actions = [tuple(points.index(op[v]) for v in points) for op in (negate, invert)]
            for perm in permutations(range(4)):
                if all(perm[g[i]] == g[perm[i]] for g in actions for i in range(4)):
                    for partition in partitions:
                        image = frozenset(frozenset(perm[i] for i in pair) for pair in partition)
                        assert image == partition
                    counts["centralizer"] += 1
    assert counts["centralizer"] == 4*counts["regular"] and counts["exceptional"] == 12
    for degree, coefficient in ((3, -1), (3, 1), (4, -1)):
        total = 2 if degree == 4 else 1
        for x, y in product(range(3), repeat=2):
            rhs = x**3+coefficient*x if degree == 3 else x**4-1
            total += (y*y-rhs) % 3 == 0
        assert total == 4
    assert all((t*t+3) % 5 for t in range(5))
    print("Symmetries", dict(counts))


def progressions(size, coefficient):
    maximum = ((size-25)**2-1)//coefficient**2
    trace = [q for q in progression_primes(size, maximum) if (q-1)//size % 2]
    step = 2*size
    last = (maximum+1)//step
    valid = bytearray([1])*(last+1)
    for p in primes_through(isqrt(maximum))[1:]:
        first = pow(step, -1, p)
        if first <= last:
            valid[first::p] = bytes((last-first)//p+1)
    torus = [step*k-1 for k in range(1, last+1) if valid[k]]
    return trace, torus


def height_loss(bits, target_bits):
    """Square the right side to keep the height comparison rational."""
    height = 1 << bits
    resultant = 6**5*height**10
    discriminant_size = Fraction(220**4*height**8, 125)
    multiplier = 1
    if target_bits is not None:
        target = 1 << target_bits
        multiplier = 2*target**2*(2*target)**8
    symmetry = 144*discriminant_size*multiplier
    return (resultant*symmetry)**2 * 2**12*discriminant_size**3


def largest_height(total, extra):
    lo, hi = 0, 1024
    while hi-lo > 1:
        mid = (lo+hi)//2
        if total**2 > height_loss(mid, mid if extra else None):
            lo = mid
        else:
            hi = mid
    assert total**2 > height_loss(lo, lo if extra else None)
    assert total**2 <= height_loss(hi, hi if extra else None)
    return lo


def inventory():
    for level in (21, 23):
        size = 1 << level
        for coefficient in (40, 24):
            for mode, primes in zip(("trace", "torus"), progressions(size, coefficient), strict=True):
                assert len(primes) == len(set(primes))
                assert all(fmpz(q).is_prime() and q*coefficient**2 < (size-25)**2 for q in primes)
                assert all(q % (2*size) == (size+1 if mode == "trace" else 2*size-1)
                           for q in primes)
                total = prod(primes)
                limits = [largest_height(total, extra) for extra in (False, True)]
                if coefficient == 24:
                    assert limits[0] >= 159
                print("Level, coefficient, mode, fields, last, bits, heights",
                      level, coefficient, mode, len(primes), primes[-1], total.bit_length(), limits)


def primitive_roots(field, q, size):
    for a in range(q):
        root = (field.gen()+a)**((q*q-1)//(2*size))
        if root**size == field(-1):
            break
    else:
        raise ArithmeticError("no primitive dyadic root")
    step = root**2
    for _ in range(size):
        yield root
        root *= step


def rational_maps():
    x = fmpz_poly([0, 1])
    source = 4*x**3+25*x**2-128*x
    target = 4*x**3-695*x**2-8*x
    forward = (x*(x**2+10*x+16)**2, (x**2-20*x+64)**2)
    reverse = (x*(x**2-50*x+20)**2, (5*x**2+25*x+1)**2)
    for name, (a, c), f, g, scale in (("R", forward, source, target, 1),
                                      ("S", reverse, target, source, 25)):
        j = a.derivative()*c-c.derivative()*a
        assert j.degree() == 8 and j.gcd(j.derivative()).degree() == 0
        assert a.gcd(c).degree() == 0
        assert f*j**2 == scale*c*sum(g[i]*a**i*c**(3-i) for i in range(4))
        assert f.gcd(j).degree() == 0 and g.gcd(g.derivative()).degree() == 0
        yield name, a, c, int(g[1])//4


def panel_check():
    cases = 0
    totals = {}
    maps = list(rational_maps())
    for size in (8, 16, 32, 64):
        for mode in ("trace", "torus"):
            chosen = Counter()
            for k in range(1, 41):
                if mode == "trace" and k % 2 == 0:
                    continue
                q = size*k+1 if mode == "trace" else 2*size*k-1
                split = q % 5 in (1, 4)
                if q in (2, 3, 5, 11) or chosen[split] == 2 or not fmpz(q).is_prime():
                    continue
                chosen[split] += 1
                ring = fq_default_poly_ctx(q, 2, "u")
                field = ring.base_field()
                roots = list(primitive_roots(field, q, size))
                for name, a, c, d in maps:
                    p = ring([int(i) for i in a.coeffs()])
                    r = ring([int(i) for i in c.coeffs()])
                    variants = [("plain", p, r)]
                    s = next((x for x in range(1, q) if (x*x-d) % q == 0), None)
                    if s:
                        assert mode == "trace"
                        variants.append(("symmetric", p-r*s, p+r*s))
                    for kind, top, bottom in variants:
                        cases += 1
                        counts = totals.setdefault((mode, name, kind, split), Counter())
                        for z in roots:
                            poly = top-bottom*z
                            if poly.gcd(poly.derivative()).degree():
                                counts["ramified"] += 1
                                continue
                            x = ring.gen()
                            fixed = poly.gcd(x.pow_mod(q*q, poly)-x).degree()
                            assert fixed in (0, 1, 5)
                            if fixed == 0:
                                assert x.pow_mod(q**10, poly) == x
                            if fixed == 1:
                                assert x.pow_mod(q**4, poly) == x
                            counts[fixed] += 1
    assert cases == 96 and sum(c.total() for c in totals.values()) == 2880
    for key, counts in sorted(totals.items()):
        print("Quadratic field", key, [counts[t] for t in (5, 1, 0, "ramified")])


def odd_map_check():
    x = fmpz_poly([0, 1])
    top = x*(x**4-750*x**2+28125)
    bottom = 5*(x**4+250*x**2+3125)
    jacobian = top.derivative()*bottom-top*bottom.derivative()
    target = x**4+190*x**2-1215
    source = x**4-1250*x**2-9375
    assert 25*(top**4+190*top**2*bottom**2-1215*bottom**4) == source*jacobian**2
    assert jacobian.degree() == 8 and jacobian.gcd(jacobian.derivative()).degree() == 0
    assert branch_form(top, bottom) == 5*3125000000**2*target**2
    resultant = int(top.resultant(bottom))
    separable = int(target.resultant(target.derivative()))
    assert resultant and separable

    q = 65537
    assert fmpz(q).is_prime() and (q-1-25)**2 > 24**2*q
    assert pow(3, (q-1)//2, q) == pow(5, (q-1)//2, q) == q-1
    # At y = theta*r, theta² = 3, count rational roots of f(theta*t)/theta = r.
    fibers = Counter()
    for t in range(1, q):
        u = 3*t*t % q
        assert (u*u+190*u-1215) % q
        value = t*(u*u-750*u+28125)*pow(5*(u*u+250*u+3125), -1, q) % q
        fibers[value] += 1
    assert len(fibers) == q-1 and 0 not in fibers
    print("Trace, odd map, regular singleton fibers", len(fibers))

    size, q = next((size, q) for size in (4096, 8192, 16384, 32768)
                   for q in progressions(size, 24)[1])
    assert resultant*separable % q and (1215**2-1) % q
    ring = fq_default_poly_ctx(q, 2, "u")
    field = ring.base_field()
    a = ring([int(i) for i in top.coeffs()])
    c = ring([int(i) for i in bottom.coeffs()])
    x = ring.gen()
    for index, y in enumerate(primitive_roots(field, q, size), start=1):
        assert y**(q+1) == field(1)
        poly = a-c*y
        if poly.gcd(x.pow_mod(q*q, poly)-x).degree() == 0 and x.pow_mod(q**10, poly) == x:
            assert poly.gcd(poly.derivative()).degree() == 0
            print("Torus, D, q, first irreducible target and index", size, q, y, index)
            return
    raise AssertionError("no irreducible torus fiber")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all arithmetic checks")
    tensor_check()
    symmetric_checks()
    inventory()
    panel_check()
    odd_map_check()
