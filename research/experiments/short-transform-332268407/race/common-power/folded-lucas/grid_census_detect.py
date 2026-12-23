"""Small-output tests for a pooled Lucas calculation on the census interval."""

from itertools import combinations
from math import expm1, prod
from random import Random
from statistics import median
from time import process_time_ns

from flint import ctx, fmpz
import numpy as np

from principal_mersenne import individual, pooled


def locate(labels, split, query):
    """Labels ordered by p mod 4, class 1 before class 3. Query returns G mod m."""
    root = query(0, len(labels), 20)
    if root == 1:
        return None
    if root in (11, 17, 19, 13):
        # Class 1 contributes a factor 11. Count its hits modulo 2.
        lo, hi, modulus = 0, split, 4
    else:
        # Class 3 contributes a nontrivial power of 7. Count modulo 4.
        assert root in (7, 9, 3)
        lo, hi, modulus = split, len(labels), 5
    assert lo < hi
    while hi-lo > 1:
        middle = (lo+hi)//2
        if query(lo, middle, modulus) != 1:
            hi = middle
        else:
            lo = middle
    return labels[lo]


def least_exponent(upper, lower):
    """The lesser of the two valuations is 1. Read the other one."""
    if upper == lower:
        return None
    delta = upper-lower if (upper-lower)%4 == 0 else upper+lower
    return int((delta & -delta).bit_length())-1


def controls():
    checked = visible_count = censored = cancelled = 0
    for start in (5, 7, 11, 13, 17, 31, 61, 89, 107):
        primes = [p for p in range(start,2*start-1) if fmpz(p).is_prime()]
        for n in range(1, min(4,len(primes))+1):
            for subset in combinations(primes, n):
                if n >= 3 and len(primes)>10 and subset[0] != start:
                    continue
                known = [p for p in subset if fmpz((1 << p)-1).is_prime()]
                g, lower = pooled(subset)
                assert g == prod((1 << p)-1 for p in known)
                assert least_exponent(g*lower, lower) == min(known,default=None)
                ordered = sorted(subset,key=lambda p:p%4)
                split = sum(p%4==1 for p in ordered)
                # Each child stays sorted in p. The root product was computed above.
                def query(i, j, modulus):
                    if modulus == 20:
                        return int(g%20)
                    return int(pooled(ordered[i:j])[0]%modulus)
                answer = locate(ordered, split, query)
                if g%20 == 1:
                    assert answer is None
                    censored += bool(known)
                else:
                    assert answer in known
                    visible_count += 1
                cancelled += lower > 1
                checked += 1
    print("Actual batches, located, hidden nonempty, early cancellations",
          checked, visible_count, censored, cancelled)
    assert visible_count and censored
    g, lower = pooled([15, 17, 19, 21, 23, 25, 27])
    assert lower > 1 and least_exponent(g*lower, lower) == 17

    # A separate check from explicit Bernoulli outcomes and weighted probabilities.
    ps = np.array([13,17,19,23,29,31,37,41],dtype=np.int64)
    chances = np.linspace(.01,.37,len(ps))
    oracle = 0.
    for mask in range(1 << len(ps)):
        hits = [int(p) for i,p in enumerate(ps) if mask>>i & 1]
        if prod((1<<p)-1 for p in hits)%20 != 1:
            oracle += prod(q if mask>>i & 1 else 1-q for i,q in enumerate(chances))
    assert abs(oracle - detect_probability(ps,chances)) < 1e-13


def detect_probability(labels, probs):
    # Character sums for even count of class 1 and count 0 mod 4 of class 3.
    a = probs[labels%4 == 1]
    b = probs[labels%4 == 3]
    even = (1+np.exp(np.log1p(-2*a).sum()))/2
    zero = (1+np.exp(np.log1p(-2*b).sum())+
            2*np.exp(np.log1p((-1+1j)*b).sum()).real)/4
    return float(1-even*zero)


def dense_writes(labels, width):
    """Write one full modular state per Lucas step in each consecutive batch."""
    peak_bits = total_bits = 0
    for i in range(0, len(labels), width):
        batch = labels[i:i+width]
        state_bits = int(batch.sum())
        peak_bits = max(peak_bits, state_bits)
        total_bits += state_bits * int(batch[-1])
    return peak_bits, total_bits


def census(labels, probs):
    assert labels[-1]<=2*labels[0]-2 and np.all(labels%2 == 1)
    # For m<20 use the visibility bound from nonidentity factors or parity.
    hazard = -np.log1p(-probs)
    bounds = {}
    for modulus in range(2,20):
        if modulus in (4,8,12,16):
            bounds[modulus] = -expm1(float(np.log1p(-2*probs).sum()))/2
            continue
        odd = modulus if modulus%2 else modulus//2
        if odd == 1:
            bounds[modulus] = 0
            continue
        period = next(j for j in range(1,odd) if pow(2,j,odd)==1)
        bounds[modulus] = -expm1(-float(hazard[labels%period != 1%period].sum()))
    best = max(bounds,key=bounds.get)
    probability = detect_probability(labels,probs)
    print("Best upper bound below 20, modulus, bound, probability at 20",
          best,bounds[best],probability)
    assert bounds[best] < .5 < probability

    # Independent Poisson approximation. The TV error is at most twice sum p_i^2.
    x, y = (float(probs[labels%4 == j].sum()) for j in (1,3))
    even = (1+np.exp(-2*x))/2
    four = (1+np.exp(-2*y)+2*np.exp(-y)*np.cos(y))/4
    tolerance = 2*float(probs@probs)
    assert abs(1-even*four-probability) <= tolerance
    print("Class means, Poisson probability, tolerance",x,y,1-even*four,tolerance)
    for scale in (.98, .9858, .9859):
        print("Relative prime probabilities and detection", scale,
              detect_probability(labels, probs*scale))

    # For every grouping, max(p) times sum(p) is at least sum(p^2).
    assert np.all(np.diff(labels) > 0)
    bits_per_year = 8 * 320_000_000_000 * 365 * 86400
    floor = sum(int(p)**2 for p in labels)
    print("Minimum dense write years across partitions", floor/bits_per_year)
    for width in (64, len(labels)):
        peak, traffic = dense_writes(labels, width)
        assert traffic >= floor
        print("Group width, peak GB, dense write years",
              width, peak/8e9, traffic/bits_per_year)

    class_one = labels%4 == 1
    split = int(class_one.sum())
    labels = np.concatenate((labels[class_one],labels[~class_one]))
    larger = max(split,len(labels)-split)
    max_queries = 1+(larger-1).bit_length()
    print("Exponent sum, split, queries, pooled state in TB", int(labels.sum()),
          split,max_queries,labels.sum()/8e12)

    rng = Random(193327)
    found = hidden = total = 0
    for size in range(9):
        for _ in range(128):
            hits = rng.sample(range(len(labels)),size)
            visits = []
            def query(i,j,modulus):
                visits.append(j-i)
                return prod(pow(2,int(labels[k]),modulus)-1 for k in hits if i<=k<j)%modulus
            answer = locate(labels,split,query)
            assert sum(visits)<len(labels)+larger and len(visits)<=max_queries
            if answer is None:
                hidden += bool(size)
            else:
                assert any(labels[k] == answer for k in hits)
                found += 1
            total += 1
    print("Injected subsets, found, hidden nonempty",total,found,hidden)


def benchmark():
    """Time only the first query against testing every member individually."""
    labels = [p for p in range(521, 948) if fmpz(p).is_prime()]
    hits = [p for p in labels if fmpz(2**p-1).is_prime()]
    assert len(labels) == 64 and hits == [521, 607]
    for width in (4, 16, 64):
        batch = labels[:width]
        expected = [p for p in hits if p <= batch[-1]]
        product = prod(2**p-1 for p in expected)
        times = {individual: [], pooled: []}
        for trial in range(5):
            order = (individual, pooled) if trial % 2 == 0 else (pooled, individual)
            for method in order:
                start = process_time_ns()
                result = method(batch)
                times[method].append((process_time_ns()-start)/1e6)
                if method is individual:
                    assert result == expected
                else:
                    assert result[0] == product
        direct = median(times[individual])
        shared = median(times[pooled])
        print("Labels, individual ms, first query ms, ratio", width, direct, shared, shared/direct)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    benchmark()
