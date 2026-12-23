"""Ordinary divisor marks on a split-scale norm and their unconditional error."""

from collections import Counter
from fractions import Fraction as F
from math import gcd, isqrt, prod

from quadratic_line_radius_strip_singular_grid_cmspinmaskseven import (
    HEIGHT, K, SLOTS, cost, denominator,
)
from quadratic_line_radius_strip_singular_grid_cmspintail import factors

WIDTH = 48000000
B = 1 << 20
D_BITS = K-WIDTH
R = K-D_BITS//2
M = WIDTH-75
U = R-75-2*B
SMALL = 1 << 42


def conic_check(low, high):
    limit = 2*high**2
    tau = [0]*(limit+1)
    for d in range(1, limit+1, 2):
        for n in range(d, limit+1, 2*d):
            tau[n] += 1
    stats = Counter()
    for y in range(low, high+1, 4):
        ideals = prod(1+e for _, e in factors(2*y*y))
        multiplicity = Counter()
        for x in range(1, isqrt(2*y*y)+1, 2):
            n = 2*y*y-x*x
            assert n % 8 == 7
            square_parts = [1]
            for p, e in factors(n):
                square_parts = [b*p**j for b in square_parts for j in range(e//2+1)]
            for q in square_parts:
                multiplicity[n//(q*q)] += 4  # both signs of each coordinate
            stats["labels"] += 1
            if n <= 13 or n % 5 not in (2, 3):
                continue
            stats["selected"] += 1
            marked = tau[n] % 4 == 2
            prime = tau[n] == 2
            predicted = False
            for b in square_parts:
                core = n//(b*b)
                if tau[core] == 2 and dict(factors(b)).get(core, 0) % 2 == 0:
                    predicted = True
            assert marked == predicted
            kept = gcd(n, 3*5*7*11*13) == 1
            assert not prime or marked and kept
            stats["prime"] += prime
            stats["composite marks"] += marked and not prime
            stats["mask omissions"] += marked and not kept
            stats["composite remaining"] += marked and kept and not prime
        assert max(multiplicity.values()) <= 6*ideals
        stats["represented residuals"] += len(multiplicity)
        stats["representations"] += sum(multiplicity.values())
    print("Conics", low, high, dict(stats))


def packing():
    stats = Counter()
    for p in (7, 11, 13, 17, 23, 31, 41, 47, 71, 73):
        roots = [r for r in range(p*p) if (r*r-2) % (p*p) == 0]
        for depth, width, size in ((2, 16, 15), (4, 27, 24)):
            scale = 1 << depth
            occupied = set()
            for u in range(size):
                y = scale*(1024-15*u)
                for v in range(width):
                    x = 1+(27+90*v)*scale**2//2
                    hit = (2*y*y-x*x) % (p*p) == 0
                    lines = [r for r in roots if (x-y*r) % (p*p) == 0]
                    stats["missed common"] += hit and not lines
                    if x % p == y % p == 0:
                        lines.append(None)
                    assert bool(lines) == hit
                    for line in lines:
                        cell = (line, 90*scale*v//p, 30*u//p)
                        assert cell not in occupied
                        occupied.add(cell)
                    stats["labels"] += 1
                    stats["hits"] += hit
            limit = 3*(1+F(90*scale*width, p))*(1+F(30*size, p))
            assert len(occupied) <= limit
        # Test the single-q polynomial in the common branch at q itself.
        for reduced_y in range(p):
            count = sum((2*reduced_y**2-z*z) % p == 0 for z in range(p))
            assert count == (len(roots) if reduced_y else 1)
            stats["residual roots"] += 1
    assert stats["missed common"]
    print("Packing", dict(stats))


def errors():
    level = M//2-512
    integral = denominator(M)
    loss = 4/F(31415, 10000)*(1+F((R+1)//20+1, B))
    assert loss < 8 and integral > 5180000
    assert 2*level-M+2*26+43+1 < -920
    assert 168+256 < M < U and 2*WIDTH+12-U < -256
    # Relax all very small CRT, sieve and distance terms upward.
    crt = 1+F(1, 1 << 254)
    single = F(8, 1)*(F(3, B)+F(43, 1 << 256))/integral+F(1, 1 << 920)
    pairs = crt*F(9, 2*B**2)
    fourth = crt*F(5, 3*B**3)
    middle = F(3, SMALL)+F(3, 1 << 128)+F(2*(U+1), 1 << 256)
    ceiling = M+U-128
    tail = HEIGHT-2*ceiling
    linear = R-75-M-U
    quadratic = 2*(R-75)-(U-128)-M-U
    assert linear < -512 and quadratic < -512
    assert 3*(92*(ceiling+1)+180) < 1 << 64
    packed = F(3, 1 << 128)+F(1, 1 << 256)
    conic = tail-M+2*B+76
    assert conic < -512 and 6*(D_BITS+2)*(R+2)**2 < 1 << 96
    total = SLOTS*(single+pairs+fourth+middle+packed+F(1, 1 << 256))+F(1, 1 << 256)
    assert total < F(788, 10**6)
    print("Dimensions, upper cutoff bits, residual bits", M, U, R, ceiling, tail)
    print("Remainder exponents", linear, quadratic, conic)
    print("Sieve factor and denominator", float(loss), float(integral))
    print("Single, pair, fourth, middle, packed, total",
          *[float(SLOTS*value) for value in (single, pairs, fourth, middle, packed)], float(total))


def price():
    raw = 142359399
    mask = 5*B//4*50e-6+raw*1e-8+(2.77*raw+5*B//2)*5e-8
    assert mask < 90
    extra = F(289, B-34)+F(K+2, 40*((1 << 40)-2))
    assert (1+F(1, 1 << 100))/(1-extra) < F(10023, 10000)
    assert U > 40*2048+2048
    print("Mask seconds, wheel inflation", mask, float(1/(1-extra)))
    prefix = HEIGHT-D_BITS-1
    squares = 2*prefix+D_BITS-2
    linear = 9*prefix+2*(D_BITS-2)+16
    proof = [(2*squares*.0066899224+linear*rate)*HEIGHT/332192847/86400
             for rate in (0., .001)]
    cost((M+7, R-75), proof, F(788, 10**6))


if __name__ == "__main__":
    packing()
    conic_check(4, 96)
    conic_check(100, 256)
    errors()
    price()
