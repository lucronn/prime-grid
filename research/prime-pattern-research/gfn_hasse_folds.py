"""Exact small checks of a folded Hasse coefficient screen for N = M² + 1."""

from math import comb, gcd, isqrt
from time import monotonic

from flint import nmod_mat, nmod_poly
from gmpy2 import bincoef


def candidate(m):
    assert m > 0 and m % 4 == 0
    return m*m + 1


def coefficient(n):
    return int(bincoef((n-1)//2, (n-1)//4) % n)


def tiny_prime(n):
    assert 2 <= n <= 1024**2 + 1
    return all(n % j for j in range(2, isqrt(n)+1))


def trace(p):
    squares = {x*x % p for x in range(p)}
    total = 0
    for x in range(p):
        rhs = (x**3-x) % p
        if rhs:
            total += 1 if rhs in squares else -1
    return -total


def panel():
    primes = composites = passed = points = 0
    for m in range(4, 1025, 4):
        n = candidate(m)
        prime = tiny_prime(n)
        value = coefficient(n)
        if m <= 100:
            assert value == comb((n-1)//2, (n-1)//4) % n
        if prime:
            primes += 1
            assert value == 2
            if points < 12:
                assert trace(n) == 2
                points += 1
        else:
            composites += 1
            passed += value == 2
        if m in (320, 1024):
            print("M through", m, "primes retained", primes, "composites", composites,
                  "composites retained", passed, "direct traces", points)
    for q, r in ((5, 13), (17, 241)):
        n = q*r
        raw = comb((q-1)//2, (q-1)//4) * comb((r-1)//2, (r-1)//4)
        product = trace(q)*trace(r)
        assert coefficient(n) == raw % n != product % n
        print(n, "center and trace product mod N", raw % n, product % n)


# Only tiny known examples. Each entry lists the prime and its full power.
EXAMPLES = {
    8: ((5, 5), (13, 13)),
    32: ((5, 25), (41, 41)),
    64: ((17, 17), (241, 241)),
    68: ((5, 125), (37, 37)),
    76: ((53, 53), (109, 109)),
    80: ((37, 37), (173, 173)),
    100: ((73, 73), (137, 137)),
    616: ((13, 13), (17, 289), (101, 101)),
}


def characteristic(x, arg, modulus, power):
    """Annihilate arg^power in a free quotient over Z/p^a."""
    t = modulus.degree()
    if t == 0:
        return x**0
    z = arg.pow_mod(power, modulus)
    images = []
    for _ in range(t):
        images.extend(int(z[i]) for i in range(t))
        z = z*x % modulus
    return nmod_mat(t, t, images, power).charpoly()


def deformation(n, p, power, queries, reciprocal):
    """Construct a center-one change on one component, using no binomial row data."""
    x = nmod_poly([0, 1], power)
    k = (n//power-1)//4
    r = x**0
    for coeffs, compose in queries:
        q = nmod_poly(coeffs, power)
        arg = x*x+2*x if compose else x
        r *= characteristic(x, arg, q, power)
    t = r.degree()
    if reciprocal:
        assert k > t and r.reverse(t) == r*int(r[0])
        u = (r*(1+int(r[0])*x**t)).left_shift(k-t)
    else:
        assert k > 2*t
        b = next(i for i in range(t+1) if int(r[i]) % p)
        offset = t-b
        w = r*r.reverse(t)
        u = w.left_shift(k-t-offset) + w.left_shift(k-t+offset)
    assert u == u.reverse(2*k) and int(u[k]) % p
    d = (power-1)//2
    h = (n-1)//4
    stride = nmod_poly([int(u[i//power]) if i % power == 0 else 0
                        for i in range(power*u.degree()+1)], power)
    delta = (1+x)**d * stride
    assert gcd(int(delta[h]), power) == 1
    return delta*pow(int(delta[h]), -1, power)


def check_queries(m, queries, reciprocal=False):
    n = candidate(m)
    parts = EXAMPLES[m]
    h = (n-1)//4
    x = nmod_poly([0, 1], n)
    total = nmod_poly([], n)
    for p, power in parts:
        delta = deformation(n, p, power, queries, reciprocal)
        s = n//power
        idempotent = s*pow(s, -1, power) % n
        total += nmod_poly([int(v) for v in delta.coeffs()], n)*idempotent
    t = sum(len(q)-1 for q, _ in queries)
    boundary = (n - (1+(4 if reciprocal else 8)*t)*max(v for _, v in parts))//4
    assert boundary > 0 and total.degree() <= 2*h-boundary
    assert total == total.reverse(2*h) and total[h] == 1
    # The genuine binomial row is an independently generated polynomial.
    row = (1+x)**(2*h)
    assert int(row[h]) == coefficient(n)
    changed = row + total*(2-int(row[h]))
    assert changed != row and changed[h] == 2 and changed == changed.reverse(2*h)
    # Directly differentiate the difference over the full composite ring.
    jet = changed-row
    scale = x**0
    for j in range(min(p for p, _ in parts)):
        if j:
            jet = jet.derivative()*pow(j, -1, n)
            scale *= 1+x
        assert jet*scale == (changed-row)*(comb(2*h, j) % n)
        for coeffs, compose in queries:
            q = nmod_poly(coeffs, n)
            value = jet.compose_mod((2*x+x*x) % q, q) if compose else jet % q
            assert not value
    return min(p for p, _ in parts)*len(queries)


def damage_controls():
    # At order p the Hasse derivative sees the p-th power spacing.
    # Use the central monomial U=Y^k and extract at its lowest exponent minus p.
    for p, power, k in ((5, 5, 3), (5, 125, 9), (17, 289, 328)):
        assert k % p and comb(power*k, p) % power
        assert all(comb(power*k, j) % power == 0 for j in range(1, p))
    # At N=65 over the prime 13, symmetry and the two fixed endpoints
    # leave one free dimension. Add the t=1 observation to pin the center.
    n, p = 65, 13
    h = (n-1)//4
    size = 2*h+1

    def unit(i):
        return [int(i == j) for j in range(size)]

    equations = [unit(0), unit(2*h)]
    for i in range(2*h):
        equations.append([(i+1)*int(j == i+1) + (i-2*h)*int(j == i) for j in range(size)])
    for i in range(h):
        equations.append([a-b for a, b in zip(unit(i), unit(2*h-i), strict=True)])
    for root in (None, 1, 8):
        rows = equations.copy()
        if root is not None:
            rows.append([pow(root, j, p) for j in range(size)])
        rank = nmod_mat(rows, p).rank()
        assert rank == size-(root is None)
        assert nmod_mat([*rows, unit(h)], p).rank() == size
    print("Three beyond-jet failures and full 33-coefficient ranks verified")


def center_free(p, k, power, t, value):
    """Rank the reciprocal interior rows after reduction by X^t−value mod p."""
    if t == 0:
        return True
    assert value % p
    # Basis Y^k and Y^(k-i)+Y^(k+i), with Y=X^P. The common (1+X)
    # multiplier is a unit for all the chosen observations.
    assert (pow(-1, t, p)-value) % p
    equations = [[0]*k for _ in range(t)]
    for i in range(k):
        for j in {k-i, k+i}:
            exponent, remainder = divmod(power*j, t)
            equations[remainder][i] += pow(value, exponent, p)
    rank = nmod_mat(equations, p).rank()
    return nmod_mat([*equations, [1]+[0]*(k-1)], p).rank() > rank


def boundaries():
    tests = 0
    for m, parts in EXAMPLES.items():
        n = candidate(m)
        p, power = max(parts, key=lambda pair: pair[1])
        k = (n//power-1)//4
        for threshold, reciprocal in (((k+1)//2, False), (k, True)):
            # A repeated probe can lose information under the p-power map.
            # In the one inseparable example also check the next degree.
            if threshold % p == 0:
                assert (m, p, threshold, reciprocal) == (68, 5, 5, False)
                assert center_free(p, k, power, threshold, m)
                print("Repeated root control at N=4625, degree 5 still free modulo 5")
            upper = threshold + int(threshold % p == 0)
            for t in (threshold-1, upper):
                value = (-1)**(t+1) if reciprocal else m
                assert center_free(p, k, power, t, value) == (t < threshold)
                tests += 1
    print("Independent below/at separable boundary rank checks", tests)


def controls():
    count = 0
    jets = 0
    for m, parts in EXAMPLES.items():
        n = candidate(m)
        product = 1
        for p, power in parts:
            assert tiny_prime(p) and p % 4 == 1 and gcd(n//power, p) == 1
            q = power
            while q % p == 0:
                q //= p
            assert q == 1
            product *= power
        assert n == product
        k = (n//max(v for _, v in parts)-1)//4
        probes = [([], False)]
        if k >= 2:
            probes.append(([([-1]+[0]*(k-2)+[1], False)], True))
        if k >= 3:
            probes.extend([([([5, 1], False)], False), ([([1, 1], True)], False)])
        if k >= 5:
            probes.append(([([5, 1], False), ([5, 1], False)], False))
        if k >= 9:
            probes.append(([([1, 2, 1], False), ([0, 17, 1], True)], False))
        for queries, reciprocal in probes:
            jets += check_queries(m, queries, reciprocal)
            count += 1
    print("Full composite deformations", count, "quotient-jet checks", jets)
    damage_controls()
    boundaries()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the polynomial checks")
    start = monotonic()
    panel()
    print("Panel seconds", monotonic()-start)
    controls()
    for depth in (1 << 42, 442_688_211_600 << 44):
        print("Screen cutoff, arbitrary and reciprocal degree floors", depth, depth//8, depth//4)
