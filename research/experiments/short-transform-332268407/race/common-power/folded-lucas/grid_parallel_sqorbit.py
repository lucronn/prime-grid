"""Primitive complete sums after compressing the elliptic Frobenius orbits."""
from collections import Counter
from itertools import product
from math import isqrt
from time import process_time

from flint import arb, ctx, fmpz, fq_default_ctx, nmod_poly
from grid_parallel_sqbranch import character, exponent, logarithm
from grid_parallel_sqelliptic import independent

Z = nmod_poly([0, 1], 3)
CYCLIC = Z**9-1


def multiply(first, second):
    result = [Z*0]*(len(first)+len(second)-1)
    for i, left in enumerate(first):
        for j, right in enumerate(second):
            result[i+j] += left*right
    return [value % CYCLIC for value in result]


def euler_data():
    """Calculate X L' L^8. Over F_3 the only denominator is 1+X^9."""
    sources = []
    for left, right in product(range(2), repeat=2):
        coefficients = [Z*0+1]
        for degree in range(1, 6):
            counts = [0]*9
            for row in product(range(3), repeat=degree):
                other = 1+sum((-1)**i*t for i,t in enumerate(row, 1))
                weight = character(row[-1])**left*character(other)**right
                counts[exponent(row)] += weight
            coefficients.append(nmod_poly(counts, 3))
        assert [int(c(1)) for c in coefficients] == [1, left*right, 0, 0, 0, 0]
        power = coefficients
        for _ in range(3):  # L^2, L^4, L^8
            power = multiply(power, power)
        ninth = multiply(power, coefficients)
        assert [int(v[0]) for v in ninth] == [int(i == 0 or (i == 9 and left*right))
                                                for i in range(len(ninth))]
        assert all(v.degree() <= 0 for v in ninth)
        numerator = multiply(power, [i*c for i,c in enumerate(coefficients)])
        sources.append(((-1)**(left+right), bool(left*right), numerator))
    return sources


def doubling_trace(e, modulus):
    """Trace at the fixed w=2, starting with V_0=2 and V_1=4 over F_9."""
    low, high, norm = 2, 4, 1
    for bit in bin(e)[2:]:
        middle = (low*high-4*norm) % modulus
        if bit == '0':
            low, high = (low*low-2*norm) % modulus, middle
            norm = norm*norm % modulus
        else:
            low, high = middle, (high*high-18*norm) % modulus
            norm = 9*norm*norm % modulus
    return low


def residues(e, sources):
    """Raw counts mod 3 for k mod 9 across all parameters except w=2."""
    total = Z*0
    for sign, denominator, numerator in sources:
        if denominator:
            for i, value in enumerate(numerator):
                if i <= e and (e-i) % 9 == 0:
                    total += (-1)**((e-i)//9)*value
        elif e < len(numerator):
            total += sign*numerator[e]
    fixed = logarithm(doubling_trace(e, 27))
    assert fixed == e % 9
    total -= Z**fixed
    return [int(total[(logarithm(-2)+k*logarithm(4))%9]) for k in range(9)]


def leading(polynomial):
    return next((i for i,c in enumerate(polynomial.coeffs()) if c), None)


def leading_orders(counts):
    series = nmod_poly(counts, 3).compose(1+Z)
    inverse = nmod_poly([counts[-i] for i in range(len(counts))], 3).compose(1+Z)
    return leading(series), leading(series+inverse), leading(series-inverse)


def direct_curves(e):
    """Count every rational point on one curve per w-orbit over F_(3^(2e))."""
    q = 3**e
    field = fq_default_ctx(3, 2*e, "u")
    elements = [field(list(digits)) for digits in product(range(3), repeat=2*e)]
    squares = {x*x for x in elements}
    seen = set()
    counts = Counter()
    for u in elements:
        if u**q != 1-u or u in squares:
            continue
        w = u*(1-u)
        if w in seen:
            continue
        orbit = {w**(3**j) for j in range(e)}
        seen.update(orbit)
        trace = 0
        for x in elements:
            rhs = x*(x*x+x+u)
            if not rhs.is_zero():
                trace += -1 if rhs in squares else 1
        t = isqrt(q-trace//2)
        assert trace == 2*q-2*t*t
        assert (trace-1+3*int(sum(orbit, field(0)))*(e//len(orbit))) % 9 == 0
        if w == field(2):
            assert trace % 243 == doubling_trace(e, 243)
        counts[t] += len(orbit)
    assert len(seen) == (q+1)//4
    return counts


def form_residues(e, counts):
    lookup = {pow(4,k,27): k for k in range(9)}
    totals = [0]*9
    for t, multiplicity in counts.items():
        totals[lookup[t*t%27]] += multiplicity
    fixed = doubling_trace(e, 27)
    totals[lookup[(-fixed*pow(2,-1,27))%27]] -= 1
    return [n%3 for n in totals]


def check():
    started = process_time()
    sources = euler_data()
    for e in (3, 5, 7, 9, 11):
        counts = independent(e)
        if e <= 5:
            assert direct_curves(e) == counts
        row = residues(e, sources)
        assert row == form_residues(e, counts)
        print("Checked e, |W|, nonfixed counts mod 3", e, sum(counts.values()), row)
    for e, valuation in ((218103833, 3), (536870879, 2)):
        assert fmpz(e).is_prime()
        trace = doubling_trace(e, 243)
        assert (trace+2) % 3**valuation == 0 and (trace+2) % 3**(valuation+1)
        row = residues(e, sources)
        assert all(residues(e+18*j, sources) == row for j in (-1,1))
        for twist in (1,2,4,5,7,8):
            assert leading_orders([row[(twist*k)%9] for k in range(9)]) == (2,2,5)
        print("e, fixed v3, nonfixed counts, orders", e, valuation, row, leading_orders(row))
    e, a = 218103833, 109051904
    bits = arb(3).log()/arb(2).log()
    real_degree = (a-2)*bits
    orbit_lower = e*bits-arb(8*e).log()/arb(2).log()
    assert real_degree > 172843175 and orbit_lower > 345686365
    print("log2(real degree), lower bound on log2(orbits)", real_degree, orbit_lower)
    print("CPU seconds", round(process_time()-started, 4))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 96
    check()
