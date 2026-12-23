"""Target short compatible periods and measure their projected survivor classes."""
from collections import Counter
from hashlib import sha256
from math import gcd, isqrt, prod
from pathlib import Path
from tempfile import TemporaryDirectory
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_parallel_sqjoint import halves
from grid_parallel_sqperiod import BOUND as SHORT_PERIOD, repeat_hits
from grid_parallel_sqprimitive import HEIGHT, LAST, LOWER, exponents
from grid_parallel_sqprune import (
    BOUND, SURVIVORS, TOP, ZETA, Q, cycles, initial, order_mark,
    sparse_scan, survivor_flags as frozen,
)
from grid_parallel_sqsplits import strips


MODULUS = 360
LEVEL = 5
FILE = Path(__file__).with_suffix(".u32le")
SURVIVING = 6_816_818
DIGEST = "082bb06531761ba1bbb0bdccc238510e1825a4e6963fb7bfa4cc5175ac69288a"
MASK_DIGEST = "28f3cc7bfdfbec6c434a15a56138793aba98cabc5837263b8170bd28716d165c"


def survivor_flags():
    """Verified new mask, indexed by r minus one."""
    data = FILE.read_bytes()
    if sha256(data).hexdigest() != DIGEST:
        raise ValueError("Unexpected short-period witnesses")
    flags = frozen()
    flags[np.frombuffer(data,dtype="<u4")[::2]-1] = 0
    return flags


def multiplicity_checks():
    totals = Counter()
    for height in range(7,36,2):
        for group in halves(height).values():
            for item in group:
                counts = cycles(int(item.n))
                prime = bool(item.n.is_prime())
                for level in (5,6,10,59):
                    if item.a < level:
                        continue
                    root = pow(ZETA,1 << (59-level),Q)
                    m,_ = initial(counts,root)
                    assert (m == 1) == prime
                    if m > 1:
                        assert m >= min(169,1+3*2**level)
                    totals[level,"labels"] += 1
                    totals[level,"primes"] += prime
                    totals[level,"composites"] += m > 1
    for level in (5,6,10,59):
        print("Reduced level, labels, prime and composite marks",level,
              totals[level,"labels"],totals[level,"primes"],totals[level,"composites"])


def form_primes(lower=BOUND, upper=TOP):
    """Generate just the dyadic progression in the narrow cubic-residue form."""
    for y in range(1,isqrt(upper//3888)+1):
        shift = 3888*y*y
        low = isqrt(max(0,lower-shift))+1
        high = isqrt(upper-shift)
        for residue in range(1,32,2):
            if (residue**2+shift-1) % 32:
                continue
            first = low+(residue-low) % 32
            for x in range(first,high+1,32):
                if x % 3 == 0:
                    continue
                p = x*x+shift
                if (p-1) % 1024 == 0 or (p-1) % 729 == 0:
                    continue
                if fmpz(p).is_prime():
                    yield p


def periods(lower=BOUND, upper=TOP, *, with_mark=True):
    primes = sorted(set(form_primes(lower, upper)))
    eligible = 0
    for p in primes:
        assert pow(2,(p-1)//3,p) == pow(3,(p-1)//3,p) == 1
        if order_mark(p,2,LEVEL) != with_mark:
            continue
        eligible += 1
        a = 81*pow(16,-1,p) % p
        b = pow(256,-1,p)
        t = -pow(36,-1,p)*pow(2,-4*HEIGHT,p) % p
        period = (p-1)//48
        if any(pow(z,period,p) != 1 for z in (a,b,t)):
            continue
        for divisor,_ in fmpz(period).factor():
            q = int(divisor)
            while period % q == 0 and pow(a,period//q,p) == pow(b,period//q,p) == 1:
                period //= q
        if pow(t,period,p) == 1:
            yield p,a,b,t,period
    print("Form primes, required order mark, eligible",len(primes),with_mark,eligible)


def histogram(flags):
    """Histogram of (r, floor(beta*r)) without materializing all open positions."""
    width = MODULUS
    result = np.zeros(width**2,dtype=np.int64)
    block = 1 << 19
    for start in range(0,LAST,block):
        r = np.flatnonzero(flags[start:start+block]).astype(np.uint64)+start+1
        k = (r*(LOWER >> 32)+((r*(LOWER % 2**32)) >> 32)) >> 32
        cells = (r % width)*width+(k % width)
        result += np.bincount(cells.astype(np.int64),minlength=width**2)
    assert int(result.sum()) == np.count_nonzero(flags)
    return result.reshape(width,width)


def select(flags, lower=BOUND, upper=TOP, *, with_mark=True):
    hist = histogram(flags)
    population = int(hist.sum())
    tables = {}
    selected = {}
    empty = Counter()
    prior = []
    projected = 0
    for p,a,b,t,period in periods(lower, upper, with_mark=with_mark):
        if period <= SHORT_PERIOD:
            prior.append((p,period))
            continue
        width = gcd(period,MODULUS)
        if width not in tables:
            size = MODULUS//width
            tables[width] = hist.reshape(size,width,size,width).sum(axis=(0,2))
        table = tables[width]
        power = period//width
        x = pow(a,-power,p)
        y = pow(b,power,p)
        target = pow(t,power,p)
        index = {}
        value = 1
        for j in range(width):
            index.setdefault(value,[]).append(j)
            value = value*y % p
        cells = []
        for i in range(width):
            cells.extend((i,j) for j in index.get(target,()))
            target = target*x % p
        assert len(cells) == width
        support = sum(int(table[i,j]) for i,j in cells)
        if support:
            # Model the remaining odd prime projections independently,
            # excluding simultaneous multiples in the primitive exponent pair.
            correction = prod(int(q)/(int(q)+1) for q,_ in fmpz(period).factor()
                              if MODULUS % int(q))
            projected += support*width/period
            selected[p] = (period,support*width/period*correction)
        else:
            empty[width] += 1
    print("Prior short periods, empty projections",prior,sum(empty.values()))
    print("Selected, baseline, period, projected and primitive predictions",len(selected),
          round(sum(4*population/(p-1) for p in selected),3),
          round(sum(population/d for d,_ in selected.values()),3),
          round(projected,3),round(sum(score for _,score in selected.values()),3))
    return selected


def verify(flags,selected,hits):
    unique = {}
    count = Counter()
    for r,p in hits:
        assert flags[r-1] and p in selected
        v,_ = exponents(r)
        assert (1+pow(2,4*v+2,p)*pow(3,4*r+2,p)) % p == 0
        unique.setdefault(r,p)
        count[p] += 1
    best,peak = count.most_common(1)[0]
    positions = sorted(repeat_hits(best,tuple(strips())))
    assert [r for r in positions if flags[r-1]] == [r for r,p in hits if p == best]
    gaps = Counter(j-i for i,j in zip(positions,positions[1:]))
    print("Divisors, incidences, fresh, peak prime and hits, original, spacings",
          len(count),len(hits),len(unique),best,peak,len(positions),gaps)
    print("Most productive period, ratio, first hit",selected[best][0],
          (best-1)//selected[best][0],positions[0])
    for size in (50,500,2000,len(selected)):
        ranked = sorted(selected,key=lambda p:-selected[p][1])[:size]
        print("Rank cutoff, direct incidences, projected",size,sum(count[p] for p in ranked),
              round(sum(selected[p][1] for p in ranked),3))
    upper = [(r,p) for r,p in hits if order_mark(p,2,6)]
    print("Level 6 or higher, incidences and positions",len(upper),len({r for r,p in upper}))
    data = np.array(list(unique.items()),dtype="<u4").tobytes()
    flags[np.array(list(unique))-1] = 0
    mask = np.packbits(flags,bitorder="little")
    print("Survivors, data and mask digest",int(flags.sum()),sha256(data).hexdigest(),
          sha256(mask).hexdigest())
    assert int(flags.sum()) == SURVIVING
    assert sha256(data).hexdigest() == DIGEST and sha256(mask).hexdigest() == MASK_DIGEST
    return data


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks")
    ctx.threads = 1
    ctx.prec = 144
    start = process_time()
    multiplicity_checks()
    flags = frozen()
    assert np.count_nonzero(flags) == SURVIVORS
    selected = select(flags)
    with TemporaryDirectory() as tmp:
        hits = sparse_scan(Path(tmp),sorted(selected),flags)
    data = verify(flags,selected,hits)
    if not FILE.exists():
        with FILE.open("xb") as stream:
            stream.write(data)
    assert np.array_equal(flags,survivor_flags())
    print("Python CPU seconds",round(process_time()-start,4))
