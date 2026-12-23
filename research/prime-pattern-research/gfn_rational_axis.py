"""Compare complete rational symbols to tame products and a cyclic Jacobi table."""

from collections import Counter
from functools import cache
from math import gcd, prod

from flint import fmpz_mod_poly_ctx

from gfn_conjugate_spin import complete_factors
from gfn_symbol_lift import orbits
from gfn_upper_unit import quarter_log
from structure import primes_through


SMALL = primes_through(43)[1:]
PANEL = SMALL + [131, 137, 193]


@cache
def roots(r, order):
    """Explicit small character tables for the fixed prime controls."""
    assert (r-1) % order == 0
    for root in range(1, r):
        if pow(root, order, r) != 1:
            continue
        table = {pow(root, i, r): i for i in range(order)}
        if len(table) == order:
            return root, table
    raise AssertionError("missing root")


def jacobi(r, root, h, modulus):
    # Adjust only the trivial component to r.
    index = {pow(root, i, r): i for i in range(h)}
    coeff = [2*pow(h, -1, modulus) % modulus]*h
    for x in range(2, r):
        value = pow(x*(1-x), (r-1)//h, r)
        coeff[-index[value]] += 1
    ring = fmpz_mod_poly_ctx(modulus)
    return ring(coeff), ring.gen()**h-1


def permute(poly, h, multiplier):
    return poly.context()([int(poly[i*multiplier % h]) for i in range(h)])


def log_coefficients(r, root, h, a, direct):
    """Logarithm in the cyclic algebra of odd degree h, modulo 2A."""
    p = 2 << a
    modulus = p*p
    jac, cycl = jacobi(r, root, h, modulus)
    if direct:
        # Kill every odd residue-field root of unity before powering.
        size = 2
        while size % h != 1:
            size *= 2
        scale = size-1
        power = pow(jac, scale*p, cycl)
    else:
        # J times its reversal equals r plus (r-1)r/h times the all-ones sum.
        ring = jac.context()
        inverse = (permute(jac, h, -1)-ring([(r-1)//h]*h))*pow(r, -1, modulus)
        assert jac*inverse % cycl == 1
        unit = jac*jac*permute(inverse, h, pow(2, -1, h)) % cycl
        scale = 1
        power = pow(unit, p, cycl)
    diff = power-1
    assert all(int(diff[i]) % p == 0 for i in range(h))
    coeff = [int(diff[i])//p*pow(scale, -1, p) % p for i in range(h)]
    if direct:
        return coeff
    # Invert 2 minus Frobenius on coefficients modulo 2A.
    return [-sum(coeff[(i << (k+1)) % h] << k for k in range(a+1)) % p
            for i in range(h)]


@cache
def odd_table(r, a):
    dyadic = (r-1) & -(r-1)
    length = (r-1)//dyadic
    table = {1: quarter_log(1-r, a)}
    if length == 1:
        return table
    root, indices = roots(r, length)
    coeff = log_coefficients(r, root, length, a, False)
    for beta, t in indices.items():
        if t == 0:
            continue
        g = gcd(t, length)
        h = length//g
        target = (-(t//g) << a) % h
        twice = h*sum(coeff[target::h])
        assert twice % 2 == 0
        table[beta] = (twice//2) % (1 << a)
    return table


def split_value(r, residue, order):
    root, index = roots(r, order)
    return sum(index[pow(1-residue*pow(root, j, r), (r-1)//order, r)]
               * pow(j, -1, order) for j in range(1, order, 2)) % order


def tame(r, residue, a):
    """Return the predicted exponent, the two-part order and the twist."""
    order = 1 << a
    if not residue:
        return 0, 1, 0
    dyadic = (r-1) & -(r-1)
    length = (r-1)//dyadic
    beta = pow(residue, dyadic*pow(dyadic, -1, length), r)
    epsilon = residue*pow(beta, -1, r) % r
    q = 1
    while pow(epsilon, q, r) != 1:
        q *= 2
    if q >= order:
        return split_value(r, residue, order), q, 0
    value = odd_table(r, a)[beta]
    if q == 1:
        return value, q, 0
    c = order//q
    reduced = pow(beta, c, r)
    index = {pow(epsilon, i, r): i for i in range(q)}
    twist = 0
    for s in range(1, q, 2):
        x = 1-reduced*pow(epsilon, s, r)
        code = index[pow(x, (r-1)//q, r)]*pow(s, -1, q)
        twist += c*pow(s-c, -1, q)*code
    return (value+twist) % order, q, twist % order


def place_controls():
    for a in range(3, 7):
        order = 1 << a
        tested = zeros = twists = large = split = 0
        for r in PANEL:
            y = fmpz_mod_poly_ctx(r).gen()
            modulus = y**(order//2)+1
            powers = [pow(y, j, modulus) for j in range(order)]
            places = orbits(range(1, order, 2), r, order)
            exponent = (r**len(places[0])-1)//order
            for b in range(r):
                if pow(b, order//2, r) == r-1:
                    zeros += 1
                    continue
                code, q, twist = tame(r, b, a)
                product = powers[0]
                for orbit in places:
                    g = orbit[0]
                    term = pow(1-b*powers[g], exponent*pow(g, -1, order), modulus)
                    product = product*term % modulus
                assert powers[code] == product, (a, r, b, code, powers.index(product))
                tested += 1
                twists += bool(twist)
                large += q*q > order and q < order
                split += q >= order
        assert twists and large and split
        print("a, tame, zero excluded, twist needed, Q²>A with Q<A, direct split",
              a, tested, zeros, twists, large, split)


def complete_controls():
    for a, limit in ((3, 160), (4, 160), (5, 64), (6, 32)):
        order = 1 << a
        totals = Counter()
        skipped = []
        bases = list(range(2, limit+1, 2))
        if a == 5:
            bases.append(7536)
        for b in bases:
            n = b**(order//2)+1
            factors = complete_factors(n, order)
            if factors is None:
                skipped.append(b)
                continue
            assert prod(factors) == n
            totals["resolved"] += 1
            totals["composite"] += len(factors) > 1
            totals["repeated"] += len(factors) != len(set(factors))
            rows = []
            for q in factors:
                index = {pow(b, -i, q): i for i in range(order)}
                assert len(index) == order and q % order == 1
                rows.append((q, index))
            support = {p for p in primes_through(b) if b % p == 0}
            cancelled = False
            for r in sorted(support.union(SMALL)):
                if n % r == 0:
                    totals["common"] += 1
                    continue
                codes = [index[pow(r, (q-1)//order, q)] for q, index in rows]
                result = sum(codes) % order
                if r == 2:
                    totals["two nonzero"] += bool(result)
                    assert a == 3 or result == 0
                else:
                    assert result == tame(r, b % r, a)[0], (a, b, r, result)
                    totals["odd"] += 1
                    totals["odd nonzero"] += bool(result)
                if b % r == 0 and a >= 4:
                    assert result == 0
                    totals["base axes"] += 1
                    cancelled |= any(codes)
            totals["cancellation rows"] += cancelled
        assert a != 3 or totals["two nonzero"]
        print("a, complete products, skipped", a, dict(totals), skipped)


def physical_precision():
    a = 24
    checked = 0
    for r in PANEL:
        table = odd_table(r, a)
        for beta, value in table.items():
            h = 1
            while pow(beta, h, r) != 1:
                h += 1
            if h == 1:
                # The exponent 2^(a-1) kills the sign and provides a guard bit.
                assert value == ((pow(r, 1 << (a-1), 1 << (2*a+1))-1) >> (a+1))
            else:
                coeff = log_coefficients(r, beta, h, a, True)
                twice = h*coeff[-(1 << a) % h]
                assert twice % 2 == 0 and (twice//2) % (1 << a) == value
            checked += 1
    print("Physical precision, direct odd components", checked)
    print("Three at B equal to 1, -1 modulo 3", [tame(3, b, a)[0] for b in (1, 2)])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable symbol checks")
    place_controls()
    complete_controls()
    physical_precision()
