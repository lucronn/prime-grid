"""Point-count, exact-order and rational-circuit controls for N = 1 + M²."""

from decimal import Decimal as D, ROUND_CEILING, localcontext
from itertools import product
from math import prod

from flint import nmod_mat
from gmpy2 import legendre

from curve_check import affine_multiple
from structure import primes_through


def points(p, coefficient=1):
    return [(x, y) for x, y in product(range(p), repeat=2)
            if (y*y - x*(x*x - coefficient)) % p == 0]


def killed(multiple, x, root, p):
    """Move to bY² = X³ + X with X = root*x, Y = 1, b = -root*y²."""
    if x*(x*x - 1) % p == 0:
        return multiple % 2 == 0
    u = root*x % p
    b = (u**3 + u) % p
    assert b == -root*x*(x*x - 1) % p and b != 0
    return affine_multiple(multiple, (u, 0, b), p) is None


def census():
    primes = set(primes_through(400**2 + 1))
    totals = cases = exact = checked = sign_count = 0
    for m in range(4, 401, 4):
        p = m*m + 1
        if p not in primes:
            continue
        cases += 1
        support = [q for q in primes_through(m) if m % q == 0]
        count = xs = full = 0
        signs = {-1: 0, 1: 0}
        for x in range(p):
            value = legendre(x*(x*x - 1), p)
            if value < 0:
                continue
            xs += 1
            count += 1 + value
            if legendre(x, p) < 0:
                assert value == 1
                signs[legendre(x-1, p)] += 1
            if m <= 80:
                assert killed(m, x, m, p)
                good = all(not killed(m//q, x, m, p) for q in support)
                full += good * (1 + value)
                if p == 17:
                    s = x*x % p
                    assert good == ((s+1)*(s*s-6*s+1) % p == 0)
        assert count == m*m - 1 and xs == m*m//2 + 1
        assert signs[-1] == signs[1] == m*m//8
        if m <= 80:
            assert full == m*m // prod(q*q for q in support) * prod(q*q-1 for q in support)
            exact += full
            checked += count
        totals += count
        sign_count += signs[1] + signs[-1]
    assert (cases, totals, sign_count) == (30, 1441554, 360396)
    print("Census prime inputs, affine, sign-filtered, order-tested, exact", cases, totals,
          sign_count, checked, exact)
    assert len(points(37)) + 1 == 40 and len(points(17, 3)) + 1 == 26
    counts = []
    for p in (5, 13):
        samples = points(p)
        assert all(killed(8, x, 8 % p, p) and killed(4, x, 8 % p, p) for x, _ in samples)
        counts.append(len(samples))
    assert counts == [7, 7]
    print("Composite 65 affine CRT combinations killed by 8, exact order 8", prod(counts), 0)


def finite_sets():
    ranks = inversions = 0
    for p in primes_through(71)[1:]:
        samples = points(p)
        h = len(samples)
        both = {x for x, y in samples if y}
        assert 2*len(both) + 3 == h
        for x in range(p):
            u = prod(x-a for a in both) % p
            assert (x*(x*x-1)*u % p == 0) == any(i == x for i, _ in samples)
            if x in (0, 1):
                continue
            # Count the three inversions. Dropping their cost would make squares free.
            reconstructed = x + pow(pow(x-1, -1, p)-pow(x, -1, p), -1, p)
            assert reconstructed % p == x*x % p
            inversions += 1
        assert all(y*prod(x-a for a in both) % p == 0 for x, y in samples)
        for limit, predicted in ((h-1, h-1), (h, h-1), (h+1, h)):
            monomials = [(i, j) for j in (0, 1) for i in range((limit-3*j)//2 + 1)]
            matrix = [[pow(x, i, p)*y**j % p for i, j in monomials] for x, y in samples]
            assert nmod_mat(matrix, p).rank() == predicted
            ranks += 1
    p = 17
    all_x = {x for x, _ in points(p)}
    assert {x for x in range(p) if x*(x**4-1)*(x**4-6*x*x+1) % p == 0} == all_x
    print("Vanishing ranks, free-inverse controls, sharp x roots", ranks, inversions, sorted(all_x))


def batches():
    # Every nonzero linear form on two points of the seven-point affine set.
    p = 5
    samples = points(p)
    h = len(samples)
    tests = peak = 0
    for a, b, c, d, e in product(range(p), repeat=5):
        if not any((a, b, c, d, e)):
            continue
        weight = 3 if (c or e) else 2 if (b or d) else 0
        zeros = sum((a+b*x+c*y+d*u+e*v) % p == 0
                    for (x, y), (u, v) in product(samples, repeat=2))
        assert zeros <= weight*h
        peak = max(zeros, peak)
        tests += 1
    assert peak == 3*h
    # The erased denominator in (x-u)/(x-u) still has an exceptional branch.
    exceptions = sum(x == u for (x, _), (u, _) in product(samples, repeat=2))
    assert 0 < exceptions <= 2*h
    print("Two-point forms, maximum zeros, grid size, cancelled exceptions", tests, peak, h*h, exceptions)


def minimum_cost():
    with localcontext() as ctx:
        ctx.prec = 60
        # The affine set has at least 10^99999999 - 2 points. Losing a
        # factor 1-10^-40 is conservative and avoids forming that integer.
        size = D(99999999)*D(10).ln() + (1 - D("1e-40")).ln()
        for label, divisor in (("single full affine equality", 3), ("single full x", 2),
                               ("one sign branch x", 8), ("half, 2^40 probes", 6*((1 << 40)+1))):
            bits = (size - D(divisor).ln()) / D(2).ln()
            lower = int(bits.to_integral_value(rounding=ROUND_CEILING))
            assert D(".0001") < lower-bits < D(".9999")
            assert 100*lower > 99*332192807
            print(label, "log, gates", round(bits, 8), lower)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run the finite-set checks with assertions enabled")
    census()
    finite_sets()
    batches()
    minimum_cost()
