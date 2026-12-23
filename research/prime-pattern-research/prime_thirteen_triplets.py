"""Independently check the diagonal pairs and compare local translation weights."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import isqrt, log, prod
from pathlib import Path
import sys

from flint import fmpz
import numpy as np

from prime_thirteen_directions import FIRST, STEP
from prime_thirteen_holdout_check import prime
from structure import primes_through

GAP = 4*STEP-4
ORIGINAL = FIRST+STEP+4
PATTERN = 0b11100111
END = 1 << 37
MASKS = [m for m in range(256) if m.bit_count() == 6]
SPANNING = [m for m in MASKS if m & 129 == 129]


def holes(mask, width=8):
    return tuple(j for j in range(width) if not mask >> j & 1)


def pair_bits(n, width):
    return sum(1 << j for j in range(width)
               if fmpz(n+j*STEP).is_prime() and fmpz(n+j*STEP+GAP).is_prime())


def prefix(limit=1 << 25):
    """Sieve integers directly, then count pairs in each window of odd starts."""
    upper = limit+7*STEP+GAP
    sieve = np.ones(upper//2+1, dtype=np.bool_)
    sieve[0] = False
    for p in range(3, isqrt(upper)+1, 2):
        if sieve[p//2]:
            sieve[p*p//2::p] = False
    # A run of six pairs cannot start at an even integer, including 2.
    length = (limit+1)//2
    count = np.zeros(length, dtype=np.uint8)
    for j in range(8):
        left = j*STEP//2
        right = left+GAP//2
        count += sieve[left:left+length] & sieve[right:right+length]
    return {2*int(i)+1: pair_bits(2*int(i)+1, 8) for i in np.flatnonzero(count >= 6)}


def load(combined, independent):
    rows = [tuple(map(int,line.split())) for line in Path(combined).read_text().splitlines()]
    hits = dict(sorted(rows))
    assert len(rows) == len(hits)
    assert {n: m for n, m in rows if n <= 1 << 25} == prefix()
    for n, m in hits.items():
        assert 1 <= n <= END and m.bit_count() >= 6 and pair_bits(n,8) == m
    original = [n for n,m in hits.items() if m & PATTERN == PATTERN]
    assert original == list(map(int,Path(independent).read_text().split()))
    assert ORIGINAL in original
    print("All windows", len(hits), Counter(m.bit_count() for m in hits.values()))
    print("Earliest windows", list(hits.items())[:5])
    return hits, original


def profile(original):
    for start in (-1, 0):
        centers = {}
        for n in original:
            values = [n-4+i*STEP for i in range(start,start+13)]
            indices = [j for j,v in enumerate(values) if fmpz(v).is_prime()]
            assert indices == [j for j,v in enumerate(values) if prime(v)]
            centers[n] = len(indices)
        print("Crop", start, "counts", sorted(Counter(centers.values()).items()))
        print("First, next, best later", list(centers.items())[:2],
              sorted(((v,n) for n,v in centers.items() if n != ORIGINAL),reverse=True)[:6])
    print("Missing rows 3,4 by starting prime", Counter(
        tuple(prime(n+j*STEP) for j in (3,4)) for n in original))
    for n in original[:2]:
        print("Start", n, "diagonals", [(n+r*STEP, n+r*STEP+GAP)
              for r in range(8) if PATTERN >> r & 1])
        print("Gaps", [(n+r*STEP,fmpz(n+r*STEP).factor()) for r in (3,4)])


def offsets(mask):
    return [j*STEP+g for j in range(8) if mask >> j & 1 for g in (0,GAP)]


def weights():
    differences = {abs(x-y) for x,y in combinations(offsets(255),2)}
    factors = {int(p) for v in differences for p,_ in fmpz(v).factor()}
    # Replay all exceptional primes independently by trial division.
    primes = primes_through(max(differences))
    assert factors == {p for p in primes if any(d%p == 0 for d in differences)}
    weights = {}
    for mask in MASKS:
        values = offsets(mask)
        weights[mask] = prod(p-len({v%p for v in values}) for p in factors)
        assert weights[mask] > 0
    print("Primes with different local weights")
    for p in sorted(factors):
        counts = Counter(p-len({v%p for v in offsets(m)}) for m in MASKS)
        if len(counts)>1:
            print(p, sorted(counts.items()))
    return weights


def scores(hits):
    weight = weights()
    counts = {m: [n for n,x in hits.items() if x & m == m] for m in MASKS}
    for m in sorted(MASKS,key=weight.get,reverse=True):
        print("Holes", holes(m), "relative", round(weight[m]/weight[PATTERN],6),
              "observed", len(counts[m]), "first", min(counts[m],default=None))
    for masks in (SPANNING, MASKS):
        print("Comparisons",len(masks))
        top = max(weight[m] for m in masks)
        print("Top, relative to original", [holes(m) for m in masks if weight[m] == top],
              Fraction(top,weight[PATTERN]))
        total_weight = sum(weight[m] for m in masks)
        for low,high in ((0,1<<32),(1<<32,END//2),(END//2,END),(0,END)):
            panel = {m: sum(low<n<=high for n in counts[m]) for m in masks}
            total = sum(panel.values())
            gain = sum(c*log(weight[m]*len(masks)/total_weight) for m,c in panel.items())
            best = max(panel.values())
            print("Low, high, total, score, original, expected, best",low,high,total,
                  round(gain/total,7),panel[PATTERN],round(total*weight[PATTERN]/total_weight,2),
                  best, [holes(m) for m in masks if panel[m] == best])


def allowed(rows, start, size):
    # Positive center row t has value n-4+tD. A side mark has value n+tD.
    values = [j*STEP-4 for j in range(start,start+size)]+[i*STEP for i in rows]
    return all(len({v%p for v in values}) < p for p in primes_through(len(values)))


def extensions():
    accepted = {}
    locked = []
    for mask in MASKS:
        rows = set(range(8))-set(holes(mask))
        starts = [j for j in range(-4,1) if allowed(rows,j,16)]
        # Independent criterion from the proof using only the two holes.
        predicted = [h-7 for h in range(3,8) if h not in rows
                     and any(t not in rows for t in range(h+1,h+4))]
        assert starts == predicted
        accepted[mask] = starts
        if starts and all(not allowed(rows | {t},j,16) for j in starts for t in holes(mask)):
            locked.append(mask)
    for masks in (SPANNING,MASKS):
        print("16-row embeddings", len(masks), Counter(len(accepted[m]) for m in masks))
    assert locked == [PATTERN] and accepted[PATTERN] == [-4]
    print("Only locked", holes(locked[0]), "starts", accepted[PATTERN])
    for size in range(12,17):
        rows = set(range(8))-{3,4}
        for start in range(12-size,1):
            choices = []
            for p in (17,19,23):
                # Enumerate n mod p, then locate the multiple in the side column.
                residues = [n for n in range(p)
                            if all((n+i*STEP)%p for i in rows)
                            and all((n-4+t*STEP)%p for t in range(start,start+size))]
                choices.append(sorted(-n*pow(STEP,-1,p)%p for n in residues))
            if all(choices):
                assert set(choices[0]) <= {3,4}
                print("Length, start, multiple rows",size,start,choices)
    for a in range(1,24):
        assert not all(fmpz(a+i*STEP).is_prime() for i in range(12))
    for i in (-4,-3,-2,12):
        v = ORIGINAL-4+i*STEP
        print("Original center",i,v,fmpz(v).factor())


def overlaps(hits, original):
    starts = set(original)
    for k in range(1,8):
        shared = [n for n in original if n+k*STEP in starts]
        print("Separation", k, "overlaps", shared)
    # Every 9-position window reaching seven hits starts with at least six.
    nine = {n: pair_bits(n,9) for n in hits}
    top = max(m.bit_count() for m in nine.values())
    assert top >= 7
    best = [n for n, m in nine.items() if m.bit_count() == top]
    print("Nine rows", Counter(m.bit_count() for m in nine.values()),"top",best)
    for n in best:
        print(n, "holes", holes(nine[n],9))
        for j in range(9):
            left = n+j*STEP
            print(j,left,fmpz(left).factor(),left+GAP,fmpz(left+GAP).factor())
        print("Center",[(j,n-4+j*STEP) for j in range(13) if prime(n-4+j*STEP)])
        selected = set(range(9))-set(holes(nine[n],9))
        print("Full center feasible",allowed(selected,0,13))
    longest = 0
    for n in hits:
        length = 0
        while pair_bits(n+length*STEP,1):
            length += 1
        longest = max(longest,length)
    assert longest >= 6
    print("Longest run with first pair through end",longest,
          [n for n in hits if pair_bits(n,longest)==(1<<longest)-1])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    hits, original = load(*sys.argv[1:])
    profile(original)
    extensions()
    scores(hits)
    overlaps(hits, original)
