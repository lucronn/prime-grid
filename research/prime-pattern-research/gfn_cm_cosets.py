"""Exact checks for constant quadratic characters on cosets of size M/2."""

from collections import Counter
from math import comb

from flint import fmpq_poly, nmod_poly

from gfn_cm_trace import fields, orbit, squares
from structure import primes_through


def gaussian_check():
    # Arithmetic in Q[i]. Each pair below stores first and second
    # derivatives of a series with constant term one.
    i = fmpq_poly([0, 1])
    modulus = i*i+1
    r = i/2
    d = 2*r*r % modulus

    def inverse(x):
        gcd, a, _ = x.xgcd(modulus)
        assert gcd == 1
        return a % modulus

    def power(pair, exponent):
        a, b = pair
        return exponent*a, exponent*(b+(exponent-1)*a*a)

    for z in (i-2, inverse(i-2)):
        assert (5*(z*z+1)+(12-8*r)*z) % modulus == 0
        a = z*inverse(z+1)
        b = z*z*inverse(z*z-1)
        c = z*inverse(z-1)
        linear = (r, r*(r-1))
        factors = [
            (r-1, (r-1)*(r-2)),
            tuple(a*x for x in linear),
            power(((r-1)/2, (r-1)*(r-2)/3), r-1),
            power(tuple(b*x for x in linear), r-1),
        ]
        first = second = 0
        for slope, curvature in factors:
            second = (second+2*first*slope+curvature) % modulus
            first = (first+slope) % modulus
        right_first = (d-1)*c
        right_second = (d-1)*(d-2)*inverse(r+1)*(2*r*c*c-(r-1)*c)
        assert (first-right_first) % modulus == 0
        assert (second-right_second) % modulus == (233*i-31)/300
        print("Root", z, "second derivatives", second, right_second % modulus)
    assert 31**2+233**2 == 2*5**3*13*17


def polynomial(m, h_values):
    p, r = m*m+1, m//2
    d = (p-1)//2
    degree = d+r-1
    x = nmod_poly([0, 1], p)
    raw = sum(h*(x-h)**degree for h in h_values)*pow(r, -1, p)
    reduced = nmod_poly([-comb(degree, j*r) % p for j in range(2*r+1)], p)
    assert raw == reduced(x**r)
    assert int(reduced[1]) == 2*r*int(reduced[2*r]) % p
    derivative = reduced.derivative()
    assert derivative.degree() == 2*r-1
    assert list(derivative) == list(derivative)[::-1]
    return raw, derivative


def exceptional(m, y, sign, raw, derivative):
    # Direct polynomial expansion at y, before taking either log derivative.
    p, r = m*m+1, m//2
    d = (p-1)//2
    x = nmod_poly([0, 1], p)
    z = pow(y, r, p)
    other = pow(z, -1, p)
    assert z != other
    if pow(y, d, p) == 1:
        raise AssertionError("a square coset saturated the bipartite bound")
    assert m == 4
    factor = (x+1)*((x-z)*(x-other))**(r-1)
    assert derivative == int(derivative[2*r-1])*factor
    expansion = raw(y*(x+1))
    assert int(expansion[0]) == (-sign) % p
    assert all(expansion[j] == 0 for j in range(1, r))
    c = z*pow(z-1, -1, p) % p
    slope = (d-1)*c
    curvature = (d-1)*(d-2)*pow(r+1, -1, p)*(2*r*c*c-(r-1)*c)
    scale = r*int(expansion[r])
    assert (r+1)*int(expansion[r+1]) % p == scale*slope % p
    assert 2*(r+2)*int(expansion[r+2]) % p == scale*curvature % p
    assert (5*(z*z+1)+(12-8*r)*z) % p == (233*m-31) % p == 0


def run():
    gaussian_check()
    count = Counter()
    for m in [4, *fields(1200)]:
        p, r = m*m+1, m//2
        h_values = orbit(m)[::2]
        other_h = h_values[1:]
        table, _ = squares(p)
        primes = [q for q in primes_through(m) if m % q == 0]
        generator = next(g for g in range(2, p)
                         if all(pow(g, (p-1)//q, p) != 1 for q in primes))
        if m <= 40:
            raw, derivative = polynomial(m, h_values)
            count["polynomials"] += 1
        y = 1
        for j in range(2*m):
            z = pow(y, r, p)
            assert (z == 1) == (j == 0) and (z == p-1) == (j == m)
            if j in (0, m):
                signs = {2*table[(1-y*h) % p]-1 for h in h_values if y*h % p != 1}
                if len(signs) == 1:
                    print("Internal constant", m, j, signs)
                    count["H" if j == 0 else "Z"] += 1
            else:
                count["nonsquare" if j % 2 else "square"] += 1
                sign = 2*table[(1-y) % p]-1
                if all(2*table[(1-y*h) % p]-1 == sign for h in other_h):
                    print("External constant", m, y, z, sign)
                    assert m <= 40
                    exceptional(m, y, sign, raw, derivative)
                    count["external"] += 1
            y = y*generator % p
        count["fields"] += 1
    print("Direct cosets", dict(count))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable polynomial checks")
    run()
