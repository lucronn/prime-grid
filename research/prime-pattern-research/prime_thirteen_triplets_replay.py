"""Repeat the 28 censuses independently, including the eight-pair maximum."""
from collections import Counter, defaultdict
from itertools import combinations, product
from math import log, prod
from pathlib import Path
from subprocess import run
import sys

from prime_thirteen_holdout_check import prime
from prime_thirteen_triplets import END, GAP, MASKS, PATTERN, SPANNING, STEP, holes, weights
from structure import primes_through


def compare(scan, combined, original):
    expected = [tuple(map(int,line.split())) for line in Path(combined).read_text().splitlines()]
    results = {}
    by_start = defaultdict(int)
    for m in MASKS:
        if m == PATTERN:
            data = Path(original).read_text()
        else:
            data = run([scan,str(END),str(m)], text=True, capture_output=True, check=True).stdout
        starts = list(map(int,data.split()))
        assert starts == sorted(n for n,bits in expected if bits & m == m)
        for n in starts:
            by_start[n] |= m
        results[m] = starts
    assert by_start == dict(expected)
    print("Verified patterns, starts and matches",len(results),len(by_start),sum(map(len,results.values())))
    return results, by_start


def nine(by_start):
    counts = Counter()
    for n, mask in by_start.items():
        last = n+8*STEP
        mask |= int(prime(last) and prime(last+GAP)) << 8
        if mask.bit_count() >= 7:
            counts[holes(mask,9)] += 1
    one_missing = {k:v for k,v in counts.items() if len(k) <= 1}
    assert one_missing == {(4,):1}
    print("Exactly seven, eight or nine of nine",sum(counts.values())-1,one_missing)
    start = 5_141_592_503
    assert by_start[start] == 239 and by_start[start+STEP] == 247
    values = {start+i*STEP+j*2*STEP+k*5*STEP+t*GAP for i,j,k,t in product((0,1),repeat=4)}
    assert len(values) == 16 and all(prime(v) for v in values)
    print("16 primes, common opposite sum", min(values)+max(values))
    assert {min(values)+max(values)-v for v in values} == values


def relative(panel):
    reference = weights()
    # For p>13 both columns separately have six distinct residues.
    # Each common residue subtracts one from the total of twelve.
    relevant = {p for p in primes_through(GAP+7*STEP)
                if p > 13 and any((GAP-k*STEP)%p == 0 for k in range(-7,8))}
    counts = {}
    for m in MASKS:
        rows = [i for i in range(8) if m >> i & 1]
        gaps = Counter(x-y for x in rows for y in rows)
        counts[m] = {p:p-12+sum(f for k,f in gaps.items() if (GAP-k*STEP)%p == 0)
                     for p in relevant}
    for exclude in (False,True):
        w = {m:prod(v for p,v in table.items() if not exclude or p != 17)
             for m,table in counts.items()}
        if not exclude:
            assert all(w[m]*reference[PATTERN]==w[PATTERN]*reference[m] for m in MASKS)
        top = max(w.values())
        print("Without 17",exclude,"top", [holes(m) for m in MASKS if w[m] == top],
              "original rank",1+sum(v>w[PATTERN] for v in w.values()))
        for masks in (SPANNING,MASKS):
            total = sum(w[m] for m in masks)
            print("Size, mean-adjusted weight",len(masks),len(masks)*w[PATTERN]/total)
            for low,high in ((1<<32,END//2),(END//2,END),(0,END)):
                logs = [log(w[m]*len(masks)/total) for m in masks for n in panel[m] if low<n<=high]
                print(low,high,len(logs),sum(logs)/len(logs))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    panel, by_start = compare(*sys.argv[1:])
    nine(by_start)
    relative(panel)
