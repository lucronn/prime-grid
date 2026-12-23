"""Exercise the CRT shift, binary group queries and final order proof on a smaller grid."""
from collections import Counter
from math import gcd, lcm, prod
from random import Random, SystemRandom

from flint import ctx, fmpz
import numpy as np

from grid_circle_certified import verify
from grid_radial_theta import adjust, sample
from grid_radial_theta_batch import batch, kernels

FACTORS = (17,19)
Q = prod(FACTORS)
PERIOD = 15
WHEEL = lcm(*range(1,6))
SCALES = [a for a in range(1,11) if WHEEL%a==0]


def locate(size, parity, attempts=4, rng=None):
    """Return one marked rank or None. The callback accepts a bitset of ranks."""
    if size<0 or attempts<1:
        raise ValueError("Expected nonnegative size and positive attempt count")
    if not size:
        return None
    if rng is None:
        rng = SystemRandom()
    for _ in range(attempts):
        active = rng.getrandbits(size)
        if parity(active):
            break
    else:
        return None
    # The active subset has odd parity, so exactly one half has odd parity.
    left,right = 0,size
    while right-left>1:
        middle = (left+right)//2
        first = active & ((1<<middle)-1)
        if parity(first):
            active = first
            right = middle
        else:
            active ^= first
            left = middle
    assert active==1<<left
    return left


def class_check():
    targets = [u for u in range(2,4*WHEEL,4) if gcd(1+2*Q*u,WHEEL)==1]
    comparisons = 0
    for a in SCALES:
        for s in range(4):
            counts = Counter()
            step = 8*Q*a
            for u in targets:
                h = adjust(s,a,u,1,PERIOD,PERIOD)
                assert h%(4*a)==u%(4*a)
                n = 1+2*Q*h
                assert n%8==5 and gcd(n,PERIOD)==gcd(1+2*Q*a*s,PERIOD)
                counts[n%step] += 1
                comparisons += 1
            expected = {1+i*Q for i in range(8*a) if (1+i*Q)%8==5 and gcd(1+i*Q,a)==1}
            assert set(counts)==expected and len(set(counts.values()))==1
    print("Uniform CRT class checks",comparisons)


def selector_check(rng):
    checks = 0
    for size in range(1,12):
        for marked in range(1<<size):
            count = 0
            def parity(mask):
                nonlocal count
                count += 1
                return (mask & marked).bit_count()&1
            pos = locate(size,parity,4,rng)
            assert count<=4+(size-1).bit_length()
            assert pos is None or marked>>pos&1
            checks += 1
    print("Empty, single and multiple supports tested",checks)


def trial(lib,rng):
    labels = []
    for i in range(62):
        # Keep the scaled jitter to three bits and use a small stationary row.
        u,z = sample(Q,rng,WHEEL)
        k = rng.randrange(50,450)
        for a in SCALES:
            n = 1+2*Q*adjust(k,a,u,z%8,PERIOD,PERIOD)
            divisor = gcd(n,PERIOD)
            assert divisor==gcd(1+2*Q*k*a,PERIOD)
            assert n%8==5 and n<Q**3
            if divisor==1:
                labels.append(n)
    raw = batch(lib,labels)
    exact = batch(lib,labels,"exact")
    assert np.array_equal(exact,[fmpz(n).is_prime() for n in labels])
    marked = int.from_bytes(np.packbits(raw,bitorder="little").tobytes(),"little")
    def parity(mask):
        return (marked & mask).bit_count()&1
    outcomes = Counter()
    for _ in range(256):
        pos = locate(len(labels),parity,4,rng)
        if pos is None:
            outcomes["no odd query"] += 1
            continue
        n = labels[pos]
        assert raw[pos]
        good = any(verify(n,FACTORS,base) for base in range(2,18))
        assert good==bool(exact[pos])
        outcomes["certified" if good else "rejected square multiple"] += 1
    assert int(raw.sum())>=int(exact.sum())>0
    return (len(labels),int(raw.sum()),int(exact.sum())),outcomes


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    class_check()
    rng = Random(859919573)
    selector_check(rng)
    lib = kernels()
    totals = np.zeros(3,dtype=int)
    results = Counter()
    for _ in range(8):
        counts,outcomes = trial(lib,rng)
        totals += counts
        results.update(outcomes)
    print("Labels, odd coefficients, true primes",totals.tolist())
    print("Mask trials on the eight grids",results)
