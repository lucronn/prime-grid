"""Finite cost and probability bounds for the positive-norm query tree."""

from fractions import Fraction as F
from math import ceil, comb, factorial

from prime_cube_compact import LOG_HI, LOG_LO
from prime_row_origin import H, K_LOG
from prime_row_shared import LENGTH, SCALE
from prime_norm_tree import MOD, THRESHOLD


K_HALF = H//2
ACCEPT = F(".803")
POINTS = 2467000
PAIRS = F("1.725")*2**42
ALLOWANCES = 16096586-3600, 17645511-3600


def point_bounds():
    old_inverse = F("1.781")*20*LOG_LO*(1-1/(2*(20*LOG_LO)**2))
    inverse = F(2084512095586322913, SCALE)
    mu = inverse/old_inverse
    assert old_inverse > F("24.62") and inverse < F("28.93")
    assert mu < F("1.176")
    assert 155611+LENGTH < 2**22 and K_HALF-14-2**22-1 > 1000
    terms = sum(comb(2*LENGTH, j) for j in range(16))
    discrepancy = 2*F(terms, 2**400)
    conditioning = F(".22")**15/factorial(15)+F(2, 2**300)
    error = (discrepancy+mu*conditioning)/ACCEPT
    assert error < F(1, 2**65) and (mu+error)*LENGTH < POINTS
    assert 111070072+55025891 == K_HALF-457
    assert 7*LENGTH < 2**24
    assert 64*2**200*2**94 < 2**(400-90-1)
    assert 4*2**90 < 2**(432-200)
    enlargement = 1+F(1, 2**11)
    mixed = enlargement*(1+F(1, 2**90))**2*mu**2/ACCEPT
    assert mixed < F("1.725")
    assert F(12*POINTS, MOD) < F(1, 2**36)
    assert 12*(1-ACCEPT)**64 < F(1, 2**140)
    print("wheel ratio, accepted mean error, points upper, mixed constant",
          float(mu), float(error), float((mu+error)*LENGTH), float(mixed))


def expected(depth, first=1, capacity=2):
    """One root or all frontier nodes, then one query per actual split."""
    visits = F(2**(first-1))
    weighted = F(1)
    for b in range(first, depth):
        bound = min(F(2**(b-1)), F(POINTS, capacity+1))
        if capacity == 2:
            bound = min(bound, F(POINTS, THRESHOLD+1)+PAIRS/(2**(b+1)))
        visits += bound
        weighted += bound/2**b
    return visits, weighted


def schedule(reads, depth, capacity):
    # Downward-rounded inherited rates from the reverse two-band guard.
    lower, upper = F(".26347447784"), F(".26347593000")
    second, extra = F(".06941920653"), F(".000000156412")
    prime = (lower-second/capacity)*sum((1-upper)**j for j in range(reads))
    other = F(".002002")+F(1, 2**60)+reads*(extra+F(POINTS, MOD))
    return prime-other-reads*PAIRS/2**depth


def budget():
    for depth in (50, 54, 56, 64):
        visits, weighted = expected(depth)
        print("level, expected requests ceil, full-strip equivalent, mixed debit per read",
              depth, ceil(visits), float(weighted), float(PAIRS/2**depth))
        for reads, capacity in ((4, 1), (3, 2)):
            net = schedule(reads, depth, capacity)-F(".012")
            cap = ceil(reads*visits/F(".012"))
            print("legacy reads, capacity, floor, query cap, ms/query", reads, capacity,
                  float(net), cap, *(float(F(1000*t, cap)) for t in ALLOWANCES))
    depth = 64
    for first in (1, 12, 16, 18, 19, 20, 21):
        visits, weighted = expected(depth, first)
        print("frontier, requests ceil, full-list equivalent", first, ceil(visits), float(weighted))
    print("singles only, requests ceil", ceil(expected(depth, capacity=1)[0]))
    best = []
    for reads in range(3, 13):
        choices = []
        for depth in (50, 54, 56, 64):
            slack = schedule(reads, depth, 2)-F(".502")
            if slack <= 0:
                continue
            visits = expected(depth)[0]
            cap = ceil(reads*visits/slack)
            assert schedule(reads, depth, 2)-reads*visits/cap >= F(".502")
            choices.append((cap, reads, depth, slack))
        cap, reads, depth, slack = min(choices)
        print("adaptive reads, depth, slack, cap, ms", reads, depth, float(slack),
              cap, *(float(F(1000*t, cap)) for t in ALLOWANCES))
        best.append(min(choices))
    cap, reads, depth, slack = min(best)
    packed = (K_LOG*64*reads+(K_LOG-35)+7)//8
    print("best reads, depth, cap, random bytes, payload bytes", reads, depth, cap, packed, 24*cap)
    assert 24*cap < 320*10**9
    assert K_HALF-depth-28 > 166096300
    print("leaf minimum folded exponent, dense years exponent", K_HALF-64-28, K_HALF-64-28-67)


if __name__ == "__main__":
    point_bounds()
    budget()
