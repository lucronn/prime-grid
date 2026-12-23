"""Bounds on known odd factors of the variable center, using only tiny arithmetic."""

from collections import Counter
from fractions import Fraction as F
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinmaskseven import (
    HEIGHT, K, SLOTS, cost, denominator,
)


B = 1 << 20
P = B+13
EXPONENT = 1150000
WIDTH = 55000000
KNOWN = 20*EXPONENT
WIDTH_COST = KNOWN+32
D_BITS = K-WIDTH
R = K-D_BITS//2
M = WIDTH-75
V = R-75-2*B-WIDTH_COST


def physical():
    assert all(P % q for q in range(2, isqrt(P)+1)) and P % 8 == 5
    assert 13*EXPONENT < 32*F(69, 100)*B
    assert WIDTH % 4 == 0 and 3*(D_BITS-1) > HEIGHT
    assert D_BITS > 2*WIDTH+7 and (1+27*pow(2, D_BITS-1, 5)) % 5 == 0
    assert V > M+256 and V > 40*2048+2048
    high = V-D_BITS//2
    distance = max(-high, 2*WIDTH+7-D_BITS, V+1-D_BITS)
    assert distance+2 < -2*745300
    linear = R-75-M-V
    quadratic = 2*(R-75)-(V-128)-M-V
    cutoff = M+V-128
    residual = HEIGHT-2*cutoff
    conic = residual-M+R+1-KNOWN-V
    assert max(linear, quadratic, conic) < -512
    assert 6*(D_BITS+2)*(2*EXPONENT+1)*(R+2)**2 < 1 << 120
    assert 3*(92*(cutoff+1)+180) < 1 << 64
    losses = (R+1-KNOWN)//20+2
    assert F(40000, 31415)*(1+F(losses, B)) < 8
    assert 2*(M//2-512)-M+2*26+43+1 < -920
    single = F(8, 1)*(F(3, B)+F(43, 1 << 256))/denominator(M)+F(1, 1 << 920)
    low = (1+F(1, 1 << 254))*(F(9, 2*B*B)+F(5, 3*B**3))
    high_primes = F(3, 1 << 42)+F(6, 1 << 128)+F(2*(V+1)+2, 1 << 256)
    total = SLOTS*(single+low+high_primes)+F(1, 1 << 256)
    assert total < F(788, 10**6)
    print("d, R, M, V, distance exponents", D_BITS, R, M, V, high, distance, D_BITS-V-1)
    print("Packed, cutoff, residual, conic, mark upper",
          linear, quadratic, cutoff, residual, conic, float(total))

    # Count eight possible residue classes modulo 30 and allow arbitrary powers of 2.
    assert 20*73 > 1400 and 75*27 == 2025 and F(5, 4)**4 > 2
    assert sum(gcd(j, 30) == 1 for j in range(30)) == 8
    series = 8+F(8, 30)*(1 << 20)*F(5, 4)*F(100, 27)
    assert F(1, 1-F(1, 1 << 14)) / F(69, 100) < F(3, 2)
    possible = F(73, 100)*111000000+F(3, 2)*series+2
    largest_width = (K-8)//3
    minimum = F(HEIGHT-3*(largest_width-75), 2)
    assert possible < 82975000 < 83245400 < minimum
    assert 365*86400*10**15 < 1 << 75
    assert F(100000000, 64)-2*64+40-4 > 1562400
    print("Smooth supply bit upper, required lower", float(possible), float(minimum))

    prefix = HEIGHT-D_BITS-1
    squares = 2*prefix+D_BITS-2
    linear_ops = 9*prefix+2*(D_BITS-2)+16
    proof = [(2*squares*.0066899224+linear_ops*rate)*HEIGHT/332192847/86400
             for rate in (0., .001)]
    print("Forced prime-step count with p+1 branches", EXPONENT*(P+1))
    cost((M+7, R-75), proof, F(788, 10**6))


def mixed_parts():
    known = 22000000
    bits = R-75-2*B-known-32
    count = (known+32)//20
    assert 2*count < 2200004
    residual = HEIGHT-2*(M+bits-128)
    conic = residual-M+R+1-known-bits
    assert conic+2*count < -1000000
    assert max(D_BITS//2-bits, 2*WIDTH+7-D_BITS, bits+1-D_BITS)+2 < -2*745300
    assert F(40000, 31415)*(1+F((R+1-known)//20+1, B)) < 8
    extra_mask = 5*count*52e-6+(142359399*count/B+5*count)*5e-8
    assert extra_mask < 295
    print("Mixed part count, conic, extra mask seconds", count, conic, extra_mask)


def distance_check(d, width, step, offset, bits, stats):
    """Check the two-draw estimate against exact differences of high blocks."""
    half = d//2
    size = 1 << half
    upper = 1 << (bits-half)
    modulus = 1 << d
    limit = 1 << width
    hits = shared = 0
    for low in range(size):
        base = offset-step*low
        marks = []
        for high in range(upper):
            y = base-step*size*high
            value = (2*y*y-modulus//4) % modulus
            if min(value, modulus-value) <= limit:
                marks.append((high, value))
            stats["centers"] += 1
        hits += len(marks)
        shared += len(marks)**2
        for high, x in marks:
            for other, y in marks:
                change = -4*size*step*base*(high-other)
                assert (x-y-change) % modulus == 0
                assert min(change % modulus, -change % modulus) <= 2*limit
                stats["joint hits"] += 1
    assert hits*hits <= shared*size
    bound = F(1, upper)+F(4*limit, modulus)+F(1, 1 << (d-bits-1))
    assert F(shared, size*upper**2) <= bound
    stats["nontrivial bounds"] += bound < 1
    stats["nontrivial failures"] += 0 < hits < size*upper


def centers(width, supplied, stats):
    freeze = 105
    forced = 1
    for prime in supplied:
        forced *= prime
    k = 3*width+10
    d = k-width
    r = k-d//2
    offset = pow(2, r+1, forced)*pow(freeze, -1, forced) % forced
    reduced = ((2 << r)-freeze*offset)//forced
    for t in range(12):
        u = offset+forced*t
        small = (2 << r)-freeze*u
        assert small == forced*(reduced-freeze*t)
        y = small << (d//2)
        assert y % freeze == pow(2, k+1, freeze)
        for v in range(3):
            for i in range(-22, 23):
                b = 27+90*v+(i << (width-2))
                x = 1+(b << (d-1))
                n = 2*y*y-x*x
                assert n > 0 and (n % 5 in (2, 3)) == (x % 5 in (0, 1, 4))
                assert all((n % p**2 == 0) == (x % p == 0) for p in supplied)
                assert gcd(n, 105) == gcd((8 << (2*k))-x*x, 105)
                stats["slots"] += 1
                stats["extra strikes"] += gcd(x, forced) > 1 and n % 5 in (2, 3) and n % 7 != 0
    for q in (17, 19, 23, 29):
        counts = Counter()
        for t in range(q*q):
            y = forced*(reduced-freeze*t) << (d//2)
            for x in (1, q):
                counts[x] += (2*y*y-x*x) % (q*q) == 0
        assert counts[1] == (2 if q % 8 in (1, 7) else 0)
        assert counts[q] == q
        stats["residual cases"] += 2


if __name__ == "__main__":
    for widths, orders, powers in (((16, 20), (1, 2), (10, 12)), ((24, 28), (3, 4), (14, 16))):
        totals = Counter()
        for width, order in zip(widths, orders, strict=True):
            centers(width, [11]*order, totals)
            centers(width, [11]*order+[13], totals)
            for d in powers:
                for bits in range(d//2+1, d-2):
                    distance_check(d, d-5, 105*11**order, 7+order, bits, totals)
        print(widths, dict(totals))
    physical()
    mixed_parts()
