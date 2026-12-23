"""Limits for rankings by the balanced-grid spacing projections."""
from fractions import Fraction
from math import comb
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from grid_parallel_sqprimitive import HEIGHT, LAST, LOWER
from grid_parallel_sqreplicate import SURVIVORS, survivor_flags
from proth_diffusion_auxtrace import floor_sum


def floors(r):
    """Exact floor of beta*r for a vector in the original interval."""
    high = LOWER >> 32
    low = LOWER % 2**32
    return (r*high+((r*low) >> 32)) >> 32


def direction(x, z, p, power):
    """Projective coordinate over Z/(power), with power a power of p."""
    units = np.array([pow(i,-1,power) if i % p else 0 for i in range(power)])
    assert not np.any((x % p == 0) & (z % p == 0))
    horizontal = z*units[x % power] % power
    vertical = power+(x*units[z % power] % power)//p
    return np.where(x % p,horizontal,vertical)


def projected(x, z):
    return (direction(x,z,2,8)*12+direction(x,z,3,9))*6+direction(x,z,5,5)


def check_projection(raw):
    """Direct powers at a trial prime with a full width-360 projection."""
    p,d = 70_070_401,1_459_800
    assert fmpz(p).is_prime() and d % 360 == 0
    a = 81*pow(16,-1,p) % p
    b = pow(256,-1,p)
    t = -pow(36,-1,p)*pow(2,-4*HEIGHT,p) % p
    assert pow(a,d,p) == pow(b,d,p) == pow(t,d,p) == 1
    for q,_ in fmpz(d).factor():
        assert pow(a,d//int(q),p) != 1 or pow(b,d//int(q),p) != 1
    ids = np.flatnonzero(raw)
    r,k = np.divmod(ids,360)
    signature = projected(2*r+1,k-(HEIGHT+1)//2)
    counts = np.bincount(signature,minlength=576)
    checks = 0
    for width in range(1,361):
        if 360 % width:
            continue
        power = d//width
        left = np.array([pow(a,power*j,p) for j in range(360)])
        right = np.array([pow(b,power*j,p) for j in range(360)])
        hits = left[r]*right[k] % p == pow(t,power,p)
        matches = np.bincount(signature[hits],minlength=576)
        assert np.all((matches == 0) | (matches == counts))
        checks += len(ids)
    print("Projected checks on occupied raw residue pairs",checks)


def histograms():
    beta = (arb(3).log()/arb(2).log()-1)/2
    assert LOWER < beta*2**64 < LOWER+1
    assert floor_sum(LAST,2**64,LOWER,LOWER) == floor_sum(LAST,2**64,LOWER+1,LOWER+1)
    assert LAST*(1 << 32) < 2**63
    flags = survivor_flags()
    assert int(flags.sum()) == SURVIVORS
    sizes = {360:576,2520:576*8,27720:576*8*12,360360:576*8*12*14}
    tables = {m:np.zeros(n,dtype=np.int64) for m,n in sizes.items()}
    representatives = {m:np.full(n,LAST+1,dtype=np.int64) for m,n in sizes.items()}
    raw = np.zeros(360*360,dtype=np.int64)
    block = 1 << 20
    for start in range(0,LAST,block):
        r = np.flatnonzero(flags[start:start+block])+start+1
        k = floors(r)
        x,z = 2*r+1,k-(HEIGHT+1)//2
        raw += np.bincount((r % 360)*360+k % 360,minlength=len(raw))
        code = projected(x,z)
        for modulus,p in ((360,1),(2520,7),(27720,11),(360360,13)):
            if p > 1:
                code = code*(p+1)+direction(x,z,p,p)
            tables[modulus] += np.bincount(code,minlength=sizes[modulus])
            first = representatives[modulus]
            np.minimum.at(first,code,r)
            # Independent cross-product check for every row against its first member.
            other = first[code]
            difference = x*(floors(other)-(HEIGHT+1)//2)-z*(2*other+1)
            assert np.all(difference % modulus == 0)
    check_projection(raw)
    tables["raw360"] = raw
    for name,table in tables.items():
        occupied = table[table != 0]
        assert int(occupied.sum()) == SURVIVORS
        print("View, classes, min, median, max, singleton cells, positions in cells <= 14",
              name,len(occupied),int(occupied.min()),float(np.median(occupied)),
              int(occupied.max()),int((occupied == 1).sum()),int(occupied[occupied<=14].sum()))
        yield name,int(occupied.min())


def half_threshold(size, marked):
    """Least number of draws for 50%, also least marked count by symmetry."""
    target = comb(size,marked)
    low,high = 0,size
    while high-low > 1:
        guess = (high+low)//2
        if 2*comb(size-guess,marked) <= target:
            high = guess
        else:
            low = guess
    return high


def budget(size):
    ratios = []
    for tests in range(10,21):
        minimum = half_threshold(size,tests)
        median = half_threshold(SURVIVORS,minimum)
        ratios.append((Fraction(median,tests),tests,minimum,median))
        if tests in (10,14,20):
            print("Tests, minimum K, uniform median, singleton percent",
                  tests,minimum,median,round(100*tests/size,6))
    print("Maximum uniform median/budget, budget, K, median",max(ratios))


def controls():
    for size in range(11,31):
        for marked in range(1,size+1):
            median = half_threshold(size,marked)
            assert 2*comb(size-marked,median) <= comb(size,median)
            assert 2*comb(size-marked,median-1) > comb(size,median-1)
    for marked in (1,2,3):
        for size in (50,64,1425,13041):
            for tests in range(10,21):
                success = 1-Fraction(comb(size-marked,tests),comb(size,tests))
                first = sum(Fraction(comb(size-marked,j),comb(size-1,j)) for j in range(tests))
                assert success == first*marked/size


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks")
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    controls()
    for name,size in histograms():
        if size >= 20:
            print("Per-draw lift bound",round(SURVIVORS/size,6))
            budget(size)
    print("CPU seconds",round(process_time()-start,4))
