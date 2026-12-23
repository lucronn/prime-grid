"""Finite width lower bounds for the weighted coefficient on Proth inputs."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, isqrt
from time import process_time

from flint import arb, ctx, fmpz, nmod_mat

from proth_cm58theta import profile
from proth_cm58genus import split
from proth_diffusion_fareyshell import odds

U = 83_048_210
B = 1 << 24
HEIGHT = 7000
CODE = 16_416
ANCHORS = [(1, 4101, 1), (1, 4097, 2), (1, 4097, 4), (1, 4099, 8),
           (1, 4095, 16), (1, 4097, 32), (29, 763, 1)]
BUDGET = 16_500_000
CUTOFF = 66_450_000


def target_bounds():
    two = arb(2).log()
    span = arb(33)/32
    floor = (4*U-10)*two+arb(58).log()
    ceiling = floor+2*span.log()+arb("1e-20")
    assert floor > 100_000_007*arb(10).log()
    assert ceiling < 100_000_008*arb(10).log()
    assert floor > 332_192_835*two and ceiling < 332_192_836*two
    print("Decimal log bounds", (floor/arb(10).log()).str(18),
          (ceiling/arb(10).log()).str(18))
    # Check constant digit lengths even for the shifted index i.
    for base in (2, 5):
        unit = arb(base).log()
        for shift in (0, 1):
            lo = (U-5)*two-shift*(arb(6).log()+arb("1e-20"))
            hi = (U-5)*two+span.log()-shift*arb(6).log()
            if base == 2 and not shift:
                assert span < 2
            else:
                assert (lo/unit).floor() == (hi/unit).floor()
    assert U-10-BUDGET-6 >= 66_548_194
    assert 4*(U+HEIGHT)-4*CUTOFF <= CUTOFF
    # Fewer than 2^30 small-prime boundary losses, plus two tail budgets per row.
    assert 2*HEIGHT < 2**14 and CUTOFF+20 < 66_548_194


def count_support(sieve):
    classes = [c for c in range(1, 232, 2) if split(c)]
    assert len(classes) == 56
    totals = [sum(sieve[c//2:(1 << k)//2:116].count(1) for c in classes)
              for k in range(26)]
    weights = [totals[k]-totals[k-1] for k in range(1, 26)]
    bits = sum(k*weights[k-1] for k in range(1, 25))
    tail = sum(Fraction(2*weights[k-1], 1 << (k-1)) for k in range(17, 25))
    assert bits == 12_340_575 and totals[16] == 3300 and tail < Fraction(3, 5)
    assert weights[24] == 492_755 and totals[24] == 539_008
    inert = sieve[:B//2].count(1)-totals[24]-1
    assert inert == 538_861
    print("Split primes by octave", weights)
    print("Sieve bits, medium strike cap, inert", bits, float(tail), inert)
    assert 16_384 < CODE-31 and CODE <= 1 << 15
    assert comb(51_200, 25_600) >= 1 << 51_184
    width_cost = bits+14*25+2*5*25*CODE+16*totals[16]+14*25+24
    section_cost = bits+14*25+3*24*51_200+24
    height_cost = bits+HEIGHT*(8+15)*25+24
    assert max(width_cost, section_cost, height_cost) < BUDGET
    print("Digit, formal section, exponent CRT costs", width_cost, section_cost, height_cost)


def prime_sets(sieve):
    """Certify distinct split primes with ord_p(4)>HEIGHT via one prime divisor."""
    used = set()
    for g, step, needed in ((1, 1, HEIGHT), (1, 2, HEIGHT), (1, 4, HEIGHT),
                            (29, 1, HEIGHT), (1, 1, 3*HEIGHT)):
        start = len(used)
        for y in range(step, 1000, 2*step):
            term = (58//g)*y*y
            lo = isqrt(max(0, B-term)//g) | 1
            hi = isqrt(max(0, 2*B-term)//g)
            for x in range(lo, hi+1, 2):
                p = g*x*x+term
                if p <= B or p in used or not sieve[p//2]:
                    continue
                for r, _ in fmpz(p-1).factor():
                    if r <= HEIGHT or pow(4, (p-1)//int(r), p) == 1:
                        continue
                    assert (p-1) % r == 0 and r.is_prime() and fmpz(p).is_prime()
                    assert split(p) and B < p < 2*B
                    used.add(p)
                    break
                if len(used) == start+needed:
                    break
            if len(used) == start+needed:
                break
        assert len(used) == start+needed
        print("Genus, valuation step, count and last y", g, step, needed, y)


def distribution():
    anchors = [g*x*x+(58//g)*y*y for g, x, y in ANCHORS]
    assert len(set(anchors)) == 7
    assert all(B < p < 2*B and fmpz(p).is_prime() for p in anchors)
    weights = []
    for k in range(1, 7):
        total = 3*(1 << (k-1))+sum((1 << (k-1-j))*5**j for j in range(1, k))
        assert total % 5
        weights.append(total)
    print("Anchor primes and weight sums", anchors, weights)
    for sign, twice, shift in product([1, -1], [2, -2], range(8)):
        classes = [(0, sign), (0, twice), (0, 4), (1, shift)]
        cells = Counter()
        for bits in product(range(2), repeat=4):
            phase = sum(c[1]*v for c, v in zip(classes, bits))
            cells[bits[-1], phase % 8] += 1
        assert len(cells) == 16
        assert sum(1 if g or t % 2 else 5 if t % 4 else 25 if t else 0
                   for g, t in cells) == 47


def square_digit_test():
    """Small Hankel and digit sections along the actual square family."""
    start = process_time()
    for index, expected in ((1203, 1), (1369, 0)):
        S = (3073+6*index) << 12
        assert profile(S)[1] % 125 == expected
    for i in range(64):
        profile((1+6*i) << 6, direct_checks=True)
    rows = [[profile((1+6*i) << u)[1] % 125 for i in range(64)] for u in range(6, 30)]
    for k in (6, 12, 18, 24):
        matrix = nmod_mat([row[:k] for row in rows[:k]], 5)
        print("Exponent-square rank", k, matrix.rank())
    for u, side in ((9, 32), (12, 64), (16, 64)):
        values = [profile((3073+6*i) << u)[1] % 125 for i in range(side*side)]
        matrix = nmod_mat(side, side, values, 5)
        indicators = nmod_mat(side, side, [int(v == 0) for v in values], 5)
        hankel = nmod_mat([values[i:i+side] for i in range(side)], 5)
        print("u, side, coefficient, zero-flag, Hankel ranks",
              u, side, matrix.rank(), indicators.rank(), hankel.rank())
    print("Small rank CPU", process_time()-start)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    target_bounds()
    distribution()
    sieve = odds(2*B)
    count_support(sieve)
    prime_sets(sieve)
    print("Certificate CPU", process_time()-start)
    square_digit_test()
    print("Total CPU", process_time()-start)
