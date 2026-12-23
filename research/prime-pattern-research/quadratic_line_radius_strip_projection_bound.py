"""Check the period obstruction on reduced projections and the block budget."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod

from quadratic_line_radius_strip_cofactor import combine, offsets, toy_data
from quadratic_line_radius_strip_cubic_proof import log_bounds
from structure import primes_through


def rank(rows):
    basis = {}
    for bits in rows:
        while bits:
            j = bits.bit_length()-1
            if j not in basis:
                basis[j] = bits
                break
            bits ^= basis[j]
    return len(basis)


def ranks():
    for factors in ({3: 9, 5: 5, 7: 7}, {3: 3, 5: 25, 7: 7},
                    {3: 9, 5: 5, 7: 49}):
        d = prod(factors.values())
        rows = []
        for q in factors:
            classes = [0]*(d//q)
            for i in range(d):
                classes[i % len(classes)] |= 1 << i
            rows.extend(classes)
        r = rank(rows)
        phi = prod(power-power//q for q, power in factors.items())
        assert r == d-phi
        # Target the singular class at 5 when its local power is one.
        target = 0
        for i in range(d):
            if all((i % 5 == 0 if q == 5 and power == 5 else
                    i*i % power == 1) for q, power in factors.items()):
                target |= 1 << i
        assert rank(rows+[target]) == r+1
        print("Period, marginal rank, missing dimension", d, r, phi)


def cube(k, powers, p, first, fix_p):
    step = 2*prod(powers.values())
    if fix_p:
        step *= p
    corners = []
    for choices in product((0, 1), repeat=len(powers)):
        r, m = 1, 2
        for (q, power), choice in zip(powers.items(), choices):
            r = combine(r, m, k+choice*(power//q), power)
            m *= power
        if fix_p:
            r = combine(r, m, 1, p)
        u = first+(r-first) % step
        if u % p == 0:
            u += step
        assert u % p and u % 43 and first <= u < first+2*step
        assert not fix_p or u % p == 1
        corners.append(u)
    assert len(set(corners)) == len(corners)
    return corners


def blocks():
    p, e, D, radius, J, y, n0 = toy_data()
    wanted = {1371710863482631897976012897635, 1374200119551733671158276910595}
    stats = Counter()
    first = radius//10+1
    first += (first+1) % 2
    stop = (radius+4)//5
    for v in offsets(p, e, radius, J, y):
        if v not in wanted:
            continue
        wanted.remove(v)
        k = p**e*v
        A = n0+3*k*k
        for singular, fix_p in ((J, False), (J//37, False), (35, True)):
            powers = {3: D, 43: 43**2}
            powers.update({q: q for q in primes_through(37) if singular % q == 0})
            d = prod(powers.values())
            assert d == D*43**2*singular
            width = 4*d*(p if fix_p else 1)
            count = (stop-first)//width
            print("J subset, fixed p, blocks", singular, fix_p, count)
            if singular == J:
                assert count == 0
                continue
            assert count >= 1
            for i in range(min(4, count)):
                start = first+i*width
                points = cube(k, powers, p, start, fix_p)
                n = [A-3*u*u for u in points]
                assert all(radius**2 < 2*x < 2*radius**2 for x in n)
                assert sum((x-n0) % (24*d*singular) == 0 for x in n) == 1
                for q in powers:
                    period = 2*d//q
                    marginal = Counter(u % period for u in points)
                    assert set(marginal.values()) == {2}
                    stats["paired marginals"] += 1
                # Splitting immediately after the first corner invalidates pairing.
                assert sum(u <= min(points) for u in points) == 1
                # At a singular prime a superfluous square digit changes nothing.
                assert all(((u*u-k*k) % 25 == 0) == (u % 5 == 0) for u in points)
                stats["blocks"] += 1
                stats["corners"] += len(points)
        if not wanted:
            break
    assert not wanted
    print("Local controls", dict(stats))


def price():
    l2, u2 = log_bounds(F(2))
    l3, u3 = log_bounds(F(3))
    # More than sqrt(X)/21 odd positions. Floor(x) > 2x/3 for x>3.
    lower = 104_795_164*l3/u2
    upper = 69_863_443*u3/l2 + 2*24_286_631 - 2837
    assert upper < 159_301_363
    assert lower-upper-6 > 6_795_036
    assert lower-upper-6-26 > 6_795_010
    print("Conservative block exponents", int(lower-upper-6), int(lower-upper-6)-26)


if __name__ == "__main__":
    ranks()
    blocks()
    price()
