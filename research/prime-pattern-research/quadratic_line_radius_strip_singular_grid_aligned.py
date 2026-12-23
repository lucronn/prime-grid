"""Ray-restricted stock, height selection and conditional full-wheel costs."""

from fractions import Fraction as F
from itertools import combinations
from math import ceil, isqrt, prod

from flint import fmpz

from quadratic_line_radius_strip_singular_grid_ray import L, Y, form, lift, solve, symbols
from quadratic_line_radius_strip_singular_grid_tower import (
    correction, reduce_set, residues, threshold,
)
from structure import primes_through

NORMAL = (3, -7)
ANCHOR = (11, 17)


def pairs():
    seen = {}
    for u in range(1, 32, 2):
        for v in range(1, 32, 2):
            a = 9*(u+4*v) % 32
            b = 25*(2*u+25*v) % 32
            assert (a*b-form(u, v)) % 32 == 0 and (a, b) not in seen
            seen[a, b] = u, v
    assert seen[31, 31] == (3, 25) and seen[7, 7] == ANCHOR
    print("Ordered odd unit pairs", len(seen))


def small_norms():
    pools = []
    for u0, v0 in (ANCHOR, NORMAL):
        values = sorted(form(u0+32*i, v0+32*k)
                        for i in range(-4, 5) for k in range(-4, 5))
        pools.append([q for q in values if fmpz(q).is_prime()])
    checks = solutions = 0
    for a in pools[0]:
        for count in (1, 2):
            for others in combinations(pools[1], count):
                b = a*prod(others)
                if b > 10**10 or b % 3 != 1:
                    continue
                local = 0
                for y in range(1, isqrt(8*b//31)+1, 2):
                    x2 = 8*b-31*y*y
                    if isqrt(x2)**2 == x2:
                        assert 31*y*y % 64 == 63
                        local += 1
                assert local == (1 if count == 1 else 3)
                checks += 1
                solutions += local
    assert checks and solutions > checks
    print("Small norm checks, solutions", checks, solutions)


def heights():
    for s in range(6, 17):
        mod = 1 << s
        orbit = {pow(31, 2*i, mod) for i in range(1 << (s-6))}
        assert orbit == set(range(1, mod, 64))
    print("Verified height orbits through 16 bits")


def pool(kind):
    u0, v0 = kind
    u = 4096+u0
    while True:
        for offset in range(-32, 32):
            v = v0+32*offset
            q = form(u, v)
            if q > Y and fmpz(q).is_prime():
                yield q, u, v
        u += 32


def center(bound, s, required=threshold):
    wheel = [p for p in primes_through(bound) if p not in (2, 31)]
    source = pool(NORMAL)
    anchors = [next(pool(ANCHOR))]
    while len(anchors) <= required(s):
        item = next(source)
        if item[0] % 3 == 2:
            anchors.append(item)
    free = [next(source) for _ in range(len(wheel)+64)]
    assert len(set(q for q, _, _ in anchors+free)) == len(anchors)+len(free)
    columns, target = symbols(anchors+free, wheel)
    mask = (1 << len(wheel))-1
    residual = target
    for column in columns[:len(anchors)]:
        residual ^= column
    variables = [column & mask for column in columns[len(anchors):]]
    choice, used = solve([0, 0]+variables, len(wheel), residual & mask)
    chosen = anchors+[item for i, item in enumerate(free, 2) if choice >> i & 1]
    b = prod(q for q, _, _ in chosen)
    assert b % 32 == 17 and b % 3 == 1
    assert all(pow(8*b, (p-1)//2, p) == p-1 for p in wheel if p != 3)
    inert = sum(q % 3 == 2 for q, _, _ in chosen)
    assert sum(q % 24 == 17 for q, _, _ in anchors[1:]) == required(s)
    assert inert >= required(s)
    raw = correction(chosen, s, residues(s))
    assert len(raw) % 2 and all(n % 64 == 63 for n in raw)
    first = lift(b)
    j = next(j for j in range(first, first+2**(s-6))
             if (2**s-1) in reduce_set(raw, s, j))
    print("Wheel, s, mandatory, columns used, selected, inert",
          bound, s, len(anchors), used-2, len(chosen), inert)
    print("Bits, residue, initial and chosen heights, odd classes",
          b.bit_length(), b % 10**12, first, j, sorted(reduce_set(raw, s, j)))
    return chosen


def production(s=12, required=threshold):
    x = 2**100
    dim, draws, forced = 2_063_687, 2_100_000, required(s)
    degree = 768
    pi = F("3.14")
    disc = degree*(4+(10+48_574_161+2)*F(".694"))
    bracket = 2*degree*(F(70, 8*pi)+1/(4*pi)+F(6, 69))+(1/(2*pi)+F(3, 69))*disc
    delta = ((1 << 50)*bracket+degree*(Y+forced+1))*70/(x-2)
    assert delta < F(".0004")
    failure = dim-draws+draws*F(".0004")/F(".693")
    half = (1-F(".0004"))*(x-2)/(degree*70)
    trials = (2**92)*(F(forced, 1)+F(draws+1, 2))/half
    bits = 100*(forced+1+dim)
    headroom = 12+10*((1 << (s-6))-1)
    assert bits+12 < L and L+headroom < 3*117_510_945-2
    print("Disc log, bracket, maximum error, failure exponent",
          ceil(disc), ceil(bracket), float(delta), float(failure))
    print("Expected pair trials bound, random bytes, bits in product",
          ceil(trials), ceil(trials*92/8), bits)
    width = 1 << (s-3)
    print("Rotated words, residue checks, primary bytes in three rows",
          6*(bits//100)*ceil(width/64), dim*draws, 3*width//8)
    p = L+headroom-117_510_945-1
    z = 117_510_945-2
    for linear in (F(0), F(1, 1000)):
        proof = 2*(2*p+z)*F(".0066899224")+(8*p+3*z)*linear
        print("Proof/replay days, remaining after 75 reserve and 14.36 traffic days",
              float(proof/86400), float(290-F("14.36")-proof/86400))


if __name__ == "__main__":
    pairs()
    small_norms()
    heights()
    center(1024, 7)
    center(16384, 8)
    production()
