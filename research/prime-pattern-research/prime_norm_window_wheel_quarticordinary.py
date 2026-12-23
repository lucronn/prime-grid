"""Finite section, trace, pole and initial-gap checks for ordinary Gaussian parity."""

from functools import cache
from math import comb

from prime_norm_window_wheel_quarticgaussian import LOW, rows, value
from prime_norm_window_wheel_quarticneighbors import counts
from prime_norm_window_wheel_quarticprimecolumns import convolution, dilate, square_series
from prime_norm_window_wheel_quarticthreeforms import HIGH, prime_list


LIMIT = 16384
T = square_series(1, LIMIT)
H = {n*n for n in range(1, 129)}


@cache
def section(m, r):
    return {n for n in T if n % (1 << m) == r}


def product(x, y):
    return convolution(x, y, LIMIT)


def lift(f, j):
    return dilate(f, 1 << j, LIMIT)


def weight(m):
    return (4**(m-2)-1)//3


def tower(m, r):
    def node(j):
        return section(j, r % (1 << j)) if j >= 3 else set()

    x, parent, prior = node(m), node(m-1), node(m-2)
    assert lift(x, 1) ^ product(parent, x) == product(lift(T, 2*m-5), lift(parent ^ prior, 1))
    assert weight(m) == 4**(m-3)+weight(m-1)
    for ell in range(4, m):
        assert weight(m)+weight(m-1) <= 2*(weight(m)-4**(ell-3))


def dissect(m, r, u):
    mask = (1 << m)-1
    target = r*u*u & mask

    def first(y):
        return section(m, (r-y)*u*u & mask)

    def second(j, z, d):
        return lift(section(j, z*u*u % (1 << j)), d)

    tail = m+m%2
    d0 = section(m, target)
    leaves = product(d0, lift(H, tail))
    tree = product(d0, lift(H, 4))
    edges = 0
    for d in range(4, m, 2):
        height = m-d
        for z in range(1, 1 << height, 8):
            leaves ^= product(first(z << d), second(height, z, d))
        tree ^= product(first(1 << d) ^ d0, lift(T, d))
        assert 4**(d-2) >= 2**d
        for j in range(4, height+1):
            assert 4**(j+d-3) >= (1 << d)*weight(j)
            for z in range(1+(1 << (j-1)), 1 << j, 8):
                old = z-(1 << (j-1))
                tree ^= product(first(z << d) ^ first(old << d), second(j, z, d))
                edges += 1
    assert leaves == tree
    return leaves, d0, edges


def traces():
    ordinary = {n for n in range(1, LIMIT+1, 8) if counts(n)[0] % 2}
    assert ordinary == product(T, lift(H, 4))
    total = edges = pairs = 0
    for m in range(4, 12):
        modulus = 1 << m
        classes = range(1, modulus, 8)
        expected = {r: {n for n in ordinary if n % modulus == r} for r in classes}
        trace = set()
        visited = set()
        u = 1
        for i, r in enumerate(classes):
            tower(m, r)
            direct, _, changes = dissect(m, r, 1)
            assert direct == expected[r]
            total += 1
            edges += changes
            b = u*u % modulus
            assert b % 16 == 1+8*(i % 2)
            visited.add(b)
            transformed, delta, _ = dissect(m, 1, u)
            assert transformed == expected[b]
            # c=omega*(i mod 2)+j. The two binary components represent F4.
            imaginary = delta if i % 2 else set()
            lifts = [(transformed, imaginary), (transformed ^ delta, imaginary)]
            assert lifts[0][0] ^ lifts[1][0] == delta and lifts[0][1] == lifts[1][1]
            trace ^= lifts[0][0] ^ lifts[1][0]
            pairs += 1
            u = 5*u % modulus
        assert trace == T and visited == set(classes)
        if m in (10, 11):
            print("Through m, sections, changed children, lift pairs", m, total, edges, pairs)


def root(r, m):
    # Choose the lift 1 mod 4. There is one such root modulo 2^(m-1).
    x = 1
    for j in range(3, m):
        if (x*x-r) % (1 << (j+1)):
            x += 1 << (j-1)
    assert (x*x-r) % (1 << m) == 0
    return min(x, (1 << (m-1))-x)


def addresses(a):
    x = 1 << a
    m = 3*a+2
    modulus = 1 << m
    reps = set()
    least = modulus
    for v, s in rows():
        sign = (-1)**a*s
        b = 1+v*x*x+sign*x**3
        assert abs(b) < modulus and b % 16 == 1
        assert b+modulus*(1 << (a-2)) == value(a, v, sign)
        z = root(b, m)
        candidate = (1+(b-1)//2) % (modulus//2)
        assert z == min(candidate, modulus//2-candidate)
        assert 2*z >= x**3-239*x*x-2
        least = min(least, z)
        reps.add(b)
    assert len({b % modulus for b in reps}) == len(reps) == 633
    assert least*least > value(a, 239, 1)
    # Clear a common denominator in sample weights (q^i+t)/(1+q).
    # The surviving q-exponents after raising to the Mth power must be disjoint.
    for selected in (sorted(reps), sorted(reps)[:632], sorted(reps)[::2]):
        shifts = {-b+i*modulus for i, b in enumerate(selected)} | {-b for b in selected}
        assert len(shifts) == 2*len(selected)-1
    print("Height, rows, first possible square, upper band", a, len(reps), least**2, value(a, 239, 1))


def gap():
    p = 262193
    primes = [l for l in prime_list(1 << 18) if l > 11]+[p]
    assert len(primes) == 22996
    unit = 10**16
    lo = [1, 0, 0, 0]
    hi = lo.copy()
    for l in primes:
        for j in range(3, 0, -1):
            lo[j] += lo[j-1]*(unit//l)
            hi[j] += hi[j-1]*(unit//l+1)
    lower = unit**3-hi[1]*unit**2+lo[2]*unit-hi[3]
    count = 1 << 46
    cost = sum(comb(len(primes), j) for j in (1, 2, 3))
    assert 10000*lower > 564*unit**3 and cost < 2**41
    guaranteed = (count*lower)//unit**3-cost
    assert guaranteed > 0 and p*(1155*count)**2 < 1 << 131
    assert 2*(2*LOW-65)+129 == 4*LOW-1
    print("Bonferroni lower, rounding, choices retained, last within upper panel",
          lower/unit**3, cost, guaranteed, HIGH-33)


def pole():
    # Test the finite contact endpoint with the two weighted degree budgets saturated.
    for a in range(8, 33):
        size = 1 << (a-2)
        for d in range(1, 17):
            e = 16//d
            s = (1 << (2*a-3))//d
            bideg = size*d, size*(s+e*(weight(a)+4))
            r, h = bideg
            assert 16*r*h+r+h < 1 << (4*a-1)
    passed = [(a, ((1 << a)-239)*(1 << (2*a))-2 > 0 and
               (((1 << a)-239)*(1 << (2*a))-2)**2 > 4*value(a, 239, 1))
              for a in range(5, 13)]
    print("Finite degree corners, square lower bound", 25*16, passed)


if __name__ == "__main__":
    traces()
    for a in (8, 9, 10, 12, 16):
        addresses(a)
    gap()
    pole()
