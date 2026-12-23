"""Width of a joint base-five computation after all duplicate factors are removed."""
from math import isqrt, prod
from statistics import median
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_parallel_sqgaps import SURVIVORS
from grid_parallel_sqjoint import checkpoints, halves, signed_product
from grid_parallel_sqprimitive import HEIGHT, LAST, LOWER
from proth_diffusion_auxtrace import floor_sum

LABEL_BITS = 332_192_817
YEAR = 365*86400


def line_charge(span, keep):
    """A minimal kernel step requires a primitive cyclotomic factor of the gap."""
    assert keep >= 2
    scale = 2**64
    low_sum = floor_sum(span,scale,LOWER,LOWER+scale//2)
    assert low_sum == floor_sum(span,scale,LOWER+1,LOWER+1+scale//2)
    phi = np.arange(32768,dtype=np.uint64)
    for p in range(2,len(phi)):
        if phi[p] == p:
            phi[p::p] -= phi[p::p]//p
    total = 0
    chunk = 250_000
    last = span//keep
    for first in range(1,last+1,chunk):
        s = np.arange(first, min(last+1, first+chunk), dtype=np.uint64)
        # Low 64 bits of s*LOWER give the fractional part exactly.
        phase = s*np.uint64(LOWER)
        distance = np.minimum(phase,-phase)
        # Allow s units of error for truncating beta, avoiding unsigned subtraction wrap.
        lower = np.maximum(1,distance-np.minimum(distance,s))
        max_j = np.minimum(span//s, np.uint64(2**64-1)//lower)
        # Exact nearest integer to beta*s from two half words and the floor-sum check.
        high = s*(LOWER >> 32) + ((s*(LOWER % 2**32)) >> 32)
        t = (high+2**31) >> 32
        max_j = np.where(t%3 == 0,max_j,(2*max_j+1)//3)
        g = np.gcd(s,t)
        assert g.max() < len(phi)
        charge = phi[g]*((634*(s//g)+99)//100 + 9)
        copies = max_j-np.minimum(max_j,keep-1)
        # Each term is <= 16*span. The chunk sum fits uint64.
        total += int((charge*copies).sum())
    return total


def area_charge(span, keep):
    """Bound the short relations in each kernel using a hexagon of area 3/50.72."""
    total = 0
    assert 823**2*3 > 4*5072*100
    for u in range(1,isqrt(2*span//(keep-1))+1):
        # j runs from keep through span, and u^2 <= 2*span/(j-1) < (u+1)^2.
        lo = max(keep-1,2*span//((u+1)**2)+1)
        hi = min(span-1,2*span//(u*u))
        radius = 823*(u+1)+600
        # Radius in hundredths, rounded outwards. Account for one vector per sign pair.
        weight = (radius**3 + 50_720_000-1)//50_720_000
        total += max(0,hi-lo+1)*weight
    return total


def bounds():
    log3 = arb(3).log()/arb(2).log()
    beta = (log3-1)/2
    assert 4*log3 < arb(634)/100
    assert LOWER < beta*2**64 < LOWER+1
    assert 4*HEIGHT + 2*(1+log3) > LABEL_BITS
    assert LAST%2 == 0
    assert 81*pow(16,-1,13)%13 == 1 and pow(2,-8,13) == 3
    assert -pow(2,-4*HEIGHT,13)*pow(36,-1,13)%13 == 3
    for groups, keep in ((1,3),(2,2)):
        span = LAST//groups-1
        line = line_charge(span,keep)
        area = area_charge(span,keep)
        bits = (SURVIVORS*LABEL_BITS-groups*(line+area))//keep
        # Charge at least LABEL_BITS steps on each nonempty batch with a full-width store.
        years = bits*LABEL_BITS/(8*320_000_000_000*YEAR)
        print("Groups, retained layers, line and area per group, bits, decimal TB, write years",
              groups,keep,line,area,bits,bits/8e12,years)


def combined(labels,ell,compress):
    modulus = None
    if compress:
        modulus = fmpz(1)
        for label in labels:
            modulus = modulus.lcm(label.n)
    first,last = checkpoints(labels,ell,modulus)
    assert last % first == 0
    return last//first


def controls():
    runs = 0
    compressed = 0
    positives = 0
    for height in range(7,84,2):
        for ell,labels in halves(height).items():
            expected = prod((item.n for item in labels if item.n.is_prime()),start=fmpz(1))
            answer = combined(labels,ell,True)
            assert answer == combined(labels,ell,False) == signed_product(labels) == expected
            p = l = fmpz(1)
            for item in labels:
                p *= item.n
                l = l.lcm(item.n)
            compressed += l < p
            positives += answer > 1
            runs += 1
    print("Half groups, smaller lcm, positive groups",runs,compressed,positives)

    groups = list(halves(83).items())
    times = [[],[],[]]
    for i in range(9):
        answers = []
        for step in range(3):
            method = (step+i)%3
            start = process_time()
            if method == 2:
                result = [signed_product(labels) for ell,labels in groups]
            else:
                result = [combined(labels,ell,bool(method)) for ell,labels in groups]
            times[method].append(1000*(process_time()-start))
            answers.append(result)
        assert answers[0] == answers[1] == answers[2]
    print("H=83 CPU ms product, lcm, individual", [round(median(row),4) for row in times])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks")
    ctx.threads = 1
    ctx.prec = 128
    controls()
    bounds()
