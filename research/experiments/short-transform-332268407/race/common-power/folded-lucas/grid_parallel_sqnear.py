"""Uniform lower bound for unscreened alternatives in nearly exact signed cells."""
from math import isqrt
from time import process_time

import numpy as np
from flint import ctx

from grid_parallel_sqchain import EDGE, EXPONENT, LIMIT, TOTAL, extended_indices


SCALE = 1 << 42
LOST = 35
STEP = 1 << 25
LENGTH = (3**LOST*EDGE//STEP+2)//3


def bands(maximum):
    """Return small batches of eligible odd primes in each dyadic interval."""
    flags = np.ones(maximum//2, dtype=bool)
    flags[0] = False
    for p in range(3, isqrt(maximum)+1, 2):
        if flags[p//2]:
            flags[p*p//2::p] = False
    useful = np.zeros(12,dtype=bool)
    useful[[0,2,9,11]] = True
    for k in range(3,maximum.bit_length()+1):
        start = 1 << (k-2)
        stop = min(maximum//2, 2*start)
        indices = np.flatnonzero(flags[start:stop])+start
        primes = 2*indices[useful[indices%12]]+1
        if len(primes):
            yield from ((k,group) for group in np.array_split(primes,min(256,len(primes))))


def ceil_ratio(a, b):
    return (a+b-1)//b


def bounds(maximum, bits):
    """Bounds for arbitrary pairs of vetoes modulo each eligible prime."""
    lo = [SCALE]*(bits+1)
    hi = lo.copy()
    count = 0
    for k,primes in bands(maximum):
        n = len(primes)
        count += n
        mu = int((2*SCALE//primes).sum())
        assert n*2*SCALE < 2**63
        partial = mu+n-2*SCALE//int(primes[-1])
        # Update from large to small so all recursive inputs are the old bounds.
        for i in range(bits,-1,-1):
            small = hi[i-k] if i >= k else SCALE
            cost = mu+n+ceil_ratio(2*n*SCALE,1<<i)
            lo[i] = max(0,lo[i]-ceil_ratio(cost*small,SCALE))
            if i < k:
                continue
            # At any prime in the batch, at least one prime is still unused.
            prefix = partial+ceil_ratio(2*(n-1)*SCALE,1<<(i-k))
            smaller = hi[i-2*k] if i >= 2*k else SCALE
            lower = max(0,lo[i-k]-ceil_ratio(prefix*smaller,SCALE))
            mass = max(0,mu-ceil_ratio(2*n*SCALE,1<<i))
            hi[i] -= mass*lower//SCALE
            assert lo[i] <= hi[i] <= SCALE
    return lo,hi,count


def reduced():
    # Check the bounds at all lengths against actual shifted and reflected strips.
    base, a = 5, 17
    total = 2*3**base
    for cutoff in (6,24,100,1000,10000):
        lo,hi,_ = bounds(cutoff,13)
        y = 3**a
        for j in [-20,-6,0,8,20]:
            signed = 1 if j < 0 else -1
            k = 1+3*np.arange(1<<13)
            t = 1+y*j+signed*16*3**(a-13)*k
            assert np.max(np.abs(t))**2 < total*y*y
            mask = np.ones(len(k),dtype=bool)
            for _,ps in bands(cutoff):
                for p in ps:
                    target = total*pow(y,2,int(p))%p
                    mask &= (t%p)**2%p != target
            for i in range(14):
                actual = int(mask[:1<<i].sum())
                assert lo[i]*(1<<i) <= actual*SCALE <= hi[i]*(1<<i)
    print("Reduced prefix checks", 5*5*14)


def prize():
    assert EXPONENT-LOST > 1000
    assert 3**1000 > 4*TOTAL*3**(2*LOST)
    assert TOTAL > EDGE**2+1
    assert (3*LENGTH-2)*STEP <= EDGE*3**LOST
    bits = LENGTH.bit_length()-1
    lo,hi,count = bounds(20*LIMIT,bits)
    assert count == 2_334_411
    # The extended gap sieve checks the two constants against its native report.
    large_count = 4_385_681
    guaranteed = lo[-1]*LENGTH//SCALE-ceil_ratio(12*LENGTH,1000)-2*large_count
    print("Length, floor(log2), direct lower and upper densities, all exclusions lower bound",
          LENGTH,bits,lo[-1]/SCALE,hi[-1]/SCALE,guaranteed)
    assert guaranteed > 10**12
    # At two missing trits joint unsigned classes with 27 binary bits are exact.
    modulus = 1 << 27
    assert pow(3,EXPONENT,modulus//2) == 1+modulus//4
    assert 2*9*(isqrt(TOTAL)+2)+18 < modulus//2
    remaining = extended_indices(include_wider=True)
    assert len(remaining) == 123_067
    assert len(np.unique((1+remaining)%STEP)) == len(remaining)
    partners = np.isin(-remaining-2,remaining)
    print("Pairs of survivors in the same unsigned 25-bit class",int(partners.sum())//2)
    print("Original survivors, distinct signed classes",len(remaining),len(set(remaining%STEP)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    reduced()
    prize()
    print("Python CPU s",round(process_time()-start,3))
