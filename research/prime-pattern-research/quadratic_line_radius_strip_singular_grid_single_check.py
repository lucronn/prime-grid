"""Rebuild the depth-29 and depth-30 wheels with lifted cubes and row elimination."""

from fractions import Fraction
from itertools import count, islice
from math import ceil, gcd, prod

import numpy as np

from quadratic_line_radius_strip_singular_grid_ray_check import (
    L, Y, jacobi, lexicographic_basis_solution, logarithm, multiply, norm, primes,
)


BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)
SMALL = prod(BASES)


def proven_prime(q):
    # Sorenson and Webster, Strong pseudoprimes to twelve prime bases, psi_13.
    assert 41 < q < 3_317_044_064_679_887_385_961_981
    if gcd(q, SMALL) > 1:
        return False
    d = q-1
    while d % 2 == 0:
        d //= 2
    for base in BASES:
        x = pow(base, d, q)
        if x == 1:
            continue
        step = d
        while x != q-1:
            step *= 2
            if step >= q-1:
                return False
            x = x*x % q
    return True


def bounds(exponent):
    low2, high2 = logarithm(2)
    small, large = logarithm(5)
    low5, high5 = 2+small/high2, 2+large/low2
    small, large = logarithm(32)
    low31, high31 = 5-large/low2, 5-small/high2
    j = ceil((L-2-exponent*low5)/(2*low31))
    low = 3+exponent*low5+2*j*low31-L
    high = 3+exponent*high5+2*j*high31-L
    assert high-2*high31 < 1 < low < high
    return j, low, high


def cube_components(u, v, r, mod):
    # Evaluate lambda^3*r/8 in both components using r^2 = r-8.
    lam = 2*u+v, -v
    cube = multiply(multiply(lam, lam), lam)
    x, y = multiply(cube, (0, 1))
    assert x % 8 == y % 8 == 0
    x, y = x//8, y//8
    assert norm((x, y)) == (norm(lam)//2)**3
    return (x+y*r) % mod, (x+y*(1-r)) % mod


def initial_pair(t, r, mod):
    # Lift the two cube equations one bit at a time, starting at odd u,v.
    u = v = 1
    target = pow(t, 3, mod)
    for i in range(1, mod.bit_length()-1):
        step = 1 << i
        pairs = [(a, b) for a in (u, u+step) for b in (v, v+step)
                 if all((x-target) % (2*step) == 0 for x in cube_components(a, b, r, mod))]
        (u, v), = pairs
    return u, v


def stream(t, r, mod, seen):
    u0, v0 = initial_pair(t, r, mod)
    target = pow(t, 3, mod)
    for k in count(1):
        u = u0+k*mod
        for i in range(-512, 512):
            v = v0+i*mod
            q = ((4*u+v)**2+31*v*v)//8
            if q in seen or q <= Y or not proven_prime(q):
                continue
            units = cube_components(u, v, r, mod)
            assert units == (target, target) and q % mod == t*t % mod
            seen.add(q)
            yield q, units


def choose(wheel, stock):
    # Three 32-bit limbs hold the input. Each Horner step fits in 46 bits.
    limbs = np.array([[(q >> i) % 2**32 for q, _ in stock]
                      for i in (64, 32, 0)], dtype=np.uint64)
    rhs = 1 << len(stock)
    rows = [rhs | 1, rhs | 2]
    for p in wheel:
        values = limbs[0] % p
        for limb in limbs[1:]:
            values = ((values << 32)+limb) % p
        base = values.astype(np.uint32)
        powers = base.copy()
        for digit in bin((p-1)//2)[3:]:
            powers = powers*powers % p
            if digit == "1":
                powers = powers*base % p
        assert np.all((powers == 1) | (powers == p-1))
        row = int.from_bytes(np.packbits(powers != 1, bitorder="little"), "little")
        if p != 3 and p % 8 in (1, 7):
            row |= rhs
        rows.append(row)
    mask, used = lexicographic_basis_solution(rows, len(stock))
    return [entry for i, entry in enumerate(stock) if mask >> i & 1], used


def correction(chosen, r, b, j, mod):
    # Keep the ideal class and cubed odd component until the principal test.
    e = mod//4
    power = tuple(pow(x, e, mod) for x in cube_components(1, -1, r, mod))
    assert power == (1, 1)
    states = {(1, r)}
    for exponent, units in [(e, power)]+[(1, pair) for _, pair in chosen]:
        new = set()
        for k, value in states:
            for delta, unit in zip((exponent, -exponent), units):
                new ^= {((k+delta) % 3, value*unit % mod)}
        states = new
    cube, = [x for k, x in states if k == 0]
    unit = pow(cube, pow(3, -1, e), mod)
    trace = (unit+2*b*pow(unit, -1, mod)) % mod
    return (8*b-trace*trace)*pow(31, 2*j, 2*mod) % (2*mod)


def check(depth):
    mod = 1 << (depth-1)
    exponent = mod//4
    j, low, high = bounds(exponent)
    r = 1
    for _ in range(10):
        r = (1-8*pow(r, -1, mod)) % mod
    assert (r*r-r+8) % mod == 0
    z = pow(r, pow(3, -1, exponent), mod)
    t = pow(pow(31, j, mod)*(z-2*pow(z, -1, mod)), -1, mod)
    wheel = [p for p in primes() if p not in (2, 5, 31)]
    seen = set()
    stock = [next(stream(t, r, mod, seen))]
    stock.extend(islice(stream(1, r, mod, seen), len(wheel)+65))
    assert len(seen) == len(stock) and all(q % 31 for q in seen)
    chosen, used = choose(wheel, stock)
    b0 = prod(q for q, _ in chosen)

    def residue(m):
        return b0*pow(5, exponent, m) % m

    negatives = sum(jacobi(8*residue(p), p) == -1 for p in wheel if p != 3)
    assert residue(3) == 1 and residue(5) == 0 and residue(31)
    assert negatives == len(wheel)-1
    bits = b0.bit_length()
    low, high = low+bits-1, high+bits
    assert 1 < low < high < 3*117_510_945-2-L
    label = correction(chosen, r, residue(mod), j, mod)
    print("Depth, height, coordinate, anchor, first neutral", depth, j, t, stock[0][0], stock[1][0])
    print("Dimension, positions, selected, b0 bits, b0 and b residues, negatives, label",
          len(wheel), used, len(chosen), bits, b0 % 10**12, residue(10**12), negatives, label)
    print("log2(A/X) bounds", float(low), float(high))
    assert label == 2*mod-1
    if depth == 29:
        assert (j, t, stock[0][0]) == (17_800_148, 223_616_199, 59_896_132_379_126_034_342_577)
        assert (len(wheel), used, len(chosen), bits) == (1897, 1900, 953, 69773)
        assert (b0 % 10**12, negatives) == (215_984_390_833, 1896)
        assert Fraction("69779.82945572") < low < high < Fraction("69780.82945573")


if __name__ == "__main__":
    check(29)
    check(30)
