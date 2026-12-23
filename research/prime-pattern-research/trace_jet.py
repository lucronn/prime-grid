"""Exact Laurent-ring checks of the partial fractions and regularized derivatives."""

from collections import Counter
from math import comb, gcd

from overlap_check import factor
from structure import primes_through
from torsion_moment import dickson_polynomial, evaluate
from torsion_reciprocal import direct
from trace_norm import polynomial


class Cyclotomic:
    """Work modulo n and 1+z+...+z^(q-1). Normalize the last coordinate to zero."""

    def __init__(self, q, n):
        self.q = q
        self.n = n
        self.one = (1,)+(0,)*(q-1)
        self.zero = (0,)*q

    def scale(self, c, f):
        return tuple(c*x % self.n for x in f)

    def add(self, f, g):
        return tuple((x+y) % self.n for x, y in zip(f, g))

    def sub(self, f, g):
        return tuple((x-y) % self.n for x, y in zip(f, g))

    def mul(self, f, g):
        out = [0]*self.q
        for i, x in enumerate(f):
            if x:
                for j, y in enumerate(g):
                    out[(i+j) % self.q] += x*y
        return tuple((x-out[-1]) % self.n for x in out)

    def power(self, f, k):
        result = self.one
        for bit in bin(k)[2:]:
            result = self.mul(result, result)
            if bit == "1":
                result = self.mul(result, f)
        return result

    def conjugate(self, f, j):
        inverse = pow(j, -1, self.q)
        last = f[-inverse]
        return tuple((f[i*inverse % self.q]-last) % self.n for i in range(self.q))

    def at_trace(self, coeffs):
        """Horner at a = z + z^-1, using two cyclic shifts."""
        v = self.zero
        for c in reversed(coeffs):
            last = v[-2]+v[0]
            w = [(x+y-last) % self.n for x, y in zip(v[-1:]+v[:-1], v[1:]+v[:1])]
            w[0] = (w[0]+c) % self.n
            v = tuple(w)
        return v


def jet(coeffs, k):
    return [comb(i, k)*coeffs[i] for i in range(k, len(coeffs))]


def partial_fractions(q):
    """Match all q coefficients at infinity and the constant at the simple pole."""
    denominator = dickson_polynomial(q)
    denominator[0] -= 2
    psi = polynomial(q)
    expanded = [0]*(q+1)
    for i, a in enumerate(psi):
        for j, b in enumerate(psi):
            expanded[i+j] -= 2*a*b
            expanded[i+j+1] += a*b
    assert expanded == denominator
    assert sum(c*2**i for i, c in enumerate(jet(denominator, 2))) == q*q*(q*q-1)//12
    traces = [0]
    for k in range(q+1):
        central = sum(comb(k, j) for j in range(k+1) if (k-2*j) % q == 0)
        traces.append((q*central-2**k)//2)
    for k in range(q):
        coefficient = 2**k+(k+1)*traces[k+2]-4*k*traces[k]
        assert coefficient == (q*q if k == q-1 else 0)
    return denominator


def falling(n, p):
    """Compare the entire polynomial, including all nilpotent coefficients."""
    f = [1]
    for x in range(n):
        f = [0]+f
        for i in range(len(f)-1):
            f[i] = (f[i]-x*f[i+1]) % n
    predicted = [0]*(n+1)
    h = n//p
    for j in range(h+1):
        predicted[h+j*(p-1)] = (-1)**(h-j)*comb(h, j) % n
    assert f == predicted
    return f


def check(n, p, q, denominator, stats):
    ring = Cyclotomic(q, n)
    one, zero = ring.one, ring.zero
    mul, add, sub, scale = ring.mul, ring.add, ring.sub, ring.scale
    a = ring.at_trace([0, 1])
    h = n//p
    marked = p % q in (1, q-1)
    # An exponent for every unit of the unramified trace algebra.
    degree = next(i for i in range(1, q) if pow(p, i, q) in (1, q-1))
    exponent = (p**degree-1)*h
    f = falling(n, p)
    value, first, second = [ring.at_trace(jet(f, j)) for j in range(3)]
    assert value == ring.power(sub(ring.power(a, p), a), h)
    inverse = zero if marked else ring.power(value, exponent-1)
    assert (value == zero) == marked
    if marked:
        roots = [x for x in range(n) if not evaluate(polynomial(q), x, n)]
        assert len(roots) == q//2
        for root in roots:
            units = [pow(root-x, -1, n) for x in range(n) if (root-x) % p]
            assert sum(units) % n == sum(t*t for t in units) % n == 0
            stats["lifted roots"] += 1
    else:
        assert mul(value, inverse) == one
    ell = mul(first, inverse)
    square_sum = sub(mul(ell, ell), scale(2, mul(second, inverse)))
    c2 = -(q*q-1)//12
    c = scale(c2, one)
    b2, b3, b4 = [ring.at_trace(jet(denominator, j)) for j in (2, 3, 4)]
    trace = regular = zero
    for j in range(1, q//2+1):
        def conjugate(x):
            return ring.conjugate(x, j)

        t, u = conjugate(a), ring.conjugate(a, p*j)
        delta = sub(u, t)
        disc = sub(mul(t, t), scale(4, one))
        # Check Laurent coefficients by multiplying back through the denominator.
        d2, d3, d4 = conjugate(b2), conjugate(b3), conjugate(b4)
        assert mul(d2, disc) == scale(q*q, one)
        assert add(mul(d3, disc), mul(d2, t)) == zero
        constant = sub(c, scale(pow(q*q, -1, n), d2))
        assert add(mul(d4, disc), add(mul(d3, t), mul(d2, constant))) == zero
        regular = add(regular, constant)
        l, k = conjugate(ell), conjugate(square_sum)
        if marked:
            assert l == k == zero
        else:
            assert mul(l, delta) == scale(-h, one)
            assert mul(k, mul(delta, delta)) == scale(h, one)
        # Doubling permutes conjugates modulo sign. Reflection changes the sign of L.
        ratio = add(t, u)
        assert mul(ring.conjugate(ell, 2*j), ratio) == l
        assert mul(ring.conjugate(square_sum, 2*j), mul(ratio, ratio)) == k
        assert ring.conjugate(value, 2*j) == mul(conjugate(value), ring.power(ratio, h))
        trace = add(trace, sub(mul(disc, k), mul(t, l)))
        stats["conjugates"] += 1
    assert regular == scale((2-q)*(q*q-1)//24, one)
    assert trace == (zero if marked else scale(h, c))
    correction = add(c, regular) if marked else c
    result = scale(24*pow(q, -1, n), sub(trace, scale(h, correction)))
    expected, _ = direct(n, q)
    assert result == scale(expected, one)
    assert all(not x or i % 2 == 1 for i, x in enumerate(f))
    stats["inputs"] += 1
    stats["marked"] += marked
    stats["repeated"] += n > p
    stats["uncorrected errors"] += scale(24*pow(q, -1, n), trace) != result


if __name__ == "__main__":
    stats = Counter()
    primes = primes_through(20)
    for q in (5, 7, 11, 13):
        denominator = partial_fractions(q)
        for n in range(5, 344, 2):
            parts = factor(n, primes)
            if gcd(n, 6*q) == 1 and len(parts) == 1:
                check(n, parts[0][0], q, denominator, stats)
    print("jets", dict(stats))
