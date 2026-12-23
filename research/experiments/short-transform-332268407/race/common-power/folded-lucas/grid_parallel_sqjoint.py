"""A single smooth exponent chain per half extracts every prime label."""
from dataclasses import dataclass
from math import prod
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz


@dataclass(frozen=True)
class Label:
    r: int
    v: int
    a: int
    b: int
    n: fmpz


def halves(height):
    """Exact small grid. The upper bound is floor(height / log2(3))."""
    by_power = {2:[],3:[]}
    for r in range(1,height+1):
        ternary = 3**r
        if ternary > 1 << height:
            break
        v = height-(ternary.bit_length()-1)
        v += (r+v+1)%2
        a,b = 4*v+2,4*r+2
        n = (fmpz(3)**b << a)+1
        group = 2 if 1 << a > 3**b else 3
        by_power[group].append(Label(r,v,a,b,n))
    return by_power


def checkpoints(labels,ell,modulus=None):
    """Take one intermediate gcd and continue the power on the same modulus."""
    if modulus is None:
        modulus = prod((item.n for item in labels),start=fmpz(1))
    a = max(item.a for item in labels)
    b = max(item.b for item in labels)
    if ell == 2:
        cutoff = min(item.a for item in labels)-1
        exponent = fmpz(3)**b << cutoff
        extension = fmpz(1) << (a-cutoff)
    else:
        cutoff = min(item.b for item in labels)-1
        exponent = fmpz(3)**cutoff << a
        extension = fmpz(3)**(b-cutoff)
    mid = pow(fmpz(5),exponent,modulus)
    first = (mid-1).gcd(modulus)
    end = pow(mid,extension,modulus)
    last = (end-1).gcd(modulus)
    return first,last


def locations(labels,first,last):
    """Read both extreme prime coordinates without division of the two gcds."""
    difference = last-first
    if not difference:
        return None
    lo,hi = 0,labels[-1].b+1
    while lo+1 < hi:
        mid = (lo+hi)//2
        if difference % (fmpz(3)**mid):
            hi = mid
        else:
            lo = mid
    binary = (difference & -difference).bit_length()-1
    assert binary%4 == lo%4 == 2
    return (lo-2)//4,(binary-2)//4


def signed_product(labels):
    """Reference via the individual cubic/quartic endpoint."""
    answer = fmpz(1)
    for item in labels:
        U = fmpz(3)**item.r << item.v
        I = 6*U*U
        sign = 1 if U%5 == 3 else -1
        residue = pow(fmpz(5),(item.n-1)//12,item.n)
        if (2*residue-sign*3*U*(I-1)+I)%item.n == 0:
            answer *= item.n
    return answer


def shares_factors(labels):
    previous = fmpz(1)
    for item in labels:
        if item.n.gcd(previous) > 1:
            return True
        previous *= item.n
    return False


def verify():
    total = count = successes = multiple = cancelled = shared = 0
    subsets = 0
    examples = []
    for height in range(7,84,2):
        for ell,labels in halves(height).items():
            dominant = min((1<<p.a if ell == 2 else 3**p.b) for p in labels)
            assert dominant > 256
            first,last = checkpoints(labels,ell)
            primes = [p for p in labels if p.n.is_prime()]
            answer = prod((p.n for p in primes),start=fmpz(1))
            assert answer == signed_product(labels) and last == first*answer
            extreme = (primes[0].r,primes[-1].v) if primes else None
            assert locations(labels,first,last) == extreme
            if len(primes)>1:
                examples.append((height,ell,[p.r for p in primes],extreme,first))
            if height < 20:
                for p in labels:
                    assert (p.n-1)%dominant == 0
                    for factor,_ in p.n.factor():
                        if factor%dominant == 1:
                            assert p.n == factor
                for mask in range(1,(1 << len(labels))-1):
                    selected = [p for i,p in enumerate(labels) if mask >> i & 1]
                    first_cut,last_cut = checkpoints(selected,ell)
                    target = prod((p.n for p in selected if p in primes),start=fmpz(1))
                    assert last_cut == first_cut*target
                    subsets += 1
            count += 1
            total += len(labels)
            successes += len(primes)
            multiple += len(primes)>1
            cancelled += first > 1
            shared += shares_factors(labels)
    print("Labels, halves, primes, multiple, cancellation, shared factors",
          total,count,successes,multiple,cancelled,shared)
    print("Additional nonempty proper subsets",subsets)
    for sample in examples:
        print("H, base, prime indices, (first r,last v), cancelled factor",sample)


def timings():
    for height in (33,51,83):
        groups = list(halves(height).items())
        trials = [[],[]]
        for trial in range(5):
            for method in (trial%2,1-trial%2):
                start = process_time()
                if method:
                    results = [signed_product(labels) for _,labels in groups]
                else:
                    results = []
                    for ell,labels in groups:
                        first,last = checkpoints(labels,ell)
                        results.append(last//first)
                trials[method].append(1000*(process_time()-start))
                if method == trial%2:
                    initial = results
                else:
                    assert initial == results
        print("H, half sizes, shared and separate CPU ms",height,
              [len(labels) for _,labels in groups],
              [round(median(cost),4) for cost in trials])


def full_bounds():
    height = 83_048_203
    log3 = arb(3).log()/arb(2).log()
    last = int((height/log3).floor().unique_fmpz())
    assert last == 52_397_582

    def powers(r):
        floor = int((r*log3).floor().unique_fmpz())
        v = height-floor
        v += (r+v+1)%2
        return 4*v+2,4*r+2

    split = last//2
    lower = powers(1),powers(split)
    upper = powers(split+1),powers(last)
    assert lower == ((332192810,6),(166096410,104795166))
    assert upper == ((166096406,104795170),(6,209590330))
    assert lower[1][0] > lower[1][1]*log3
    assert upper[0][0] < upper[0][1]*log3
    for start,end in (lower,upper):
        print("Endpoints and log2(E)",start,end,start[0]+end[1]*log3)
    minimum = 332_192_817
    assert 4*height+arb(36).log()/arb(2).log() > minimum
    labels = 7_146_230
    bits = (labels//2)*minimum
    bytes_per_second = 320*10**9
    years = labels*minimum**2/(8*bytes_per_second*365*86400)
    assert years > 9768
    print("Larger half minimum bits, decimal TB",bits,bits/8e12)
    print("All labels, write-only years",labels,years)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks")
    ctx.prec = 120
    ctx.threads = 1
    started = process_time()
    full_bounds()
    verify()
    timings()
    print("CPU seconds",round(process_time()-started,4))
