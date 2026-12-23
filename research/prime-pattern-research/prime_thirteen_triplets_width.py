"""Change the displacement without changing the row step or the two templates."""
from collections import Counter
from math import log, prod
from pathlib import Path
from subprocess import run
import sys

from flint import fmpz

from prime_thirteen_triplets import END, MASKS, PATTERN, STEP, holes

ALTERNATIVE = 0b11011011


def values(m, width):
    return [j*STEP+g for j in range(8) if m >> j & 1 for g in (0,4*STEP-width)]


def ratios(width):
    # Differences within a column have no prime factor above 13.
    primes = {int(p) for i in range(-7,8) for p,_ in fmpz((4+i)*STEP-width).factor() if p>13}
    scores = {m:{p:p-len({v%p for v in values(m,width)}) for p in primes} for m in MASKS}
    leader = PATTERN if width == 4 else ALTERNATIVE
    best = max(local[17] for local in scores.values())
    assert [m for m in MASKS if scores[m][17]==best] == [leader]
    result = []
    for excluded in (None,17):
        w = {m:prod(t for p,t in table.items() if p!=excluded) for m,table in scores.items()}
        if not excluded:
            assert [m for m in MASKS if w[m]==max(w.values())] == [leader]
        result.append(w[ALTERNATIVE]/w[PATTERN])
    print("Width, best holes, alternatives/original with and without 17",width,holes(leader),*result)
    return result


def score(counts, weights):
    a, b = counts[PATTERN], counts[ALTERNATIVE]
    print("Original, alternative, gains per hit", a,b,
          *[(a*log(2/(1+r))+b*log(2*r/(1+r)))/(a+b) for r in weights])


def scan(check, low, high):
    counts = Counter()
    retained = {}
    for m in (PATTERN, ALTERNATIVE):
        replay = run([check,str(high),str(m),str(low),"8"],capture_output=True,check=True,text=True)
        hits = list(map(int,replay.stdout.split()))
        assert hits == sorted(set(hits))
        assert all(low<=n<=high and all(fmpz(n+v).is_prime() for v in values(m,8)) for n in hits)
        print(m, replay.stderr.strip(), "first",hits[:2])
        counts[m] = len(hits)
        retained[m] = hits
    return counts, retained


def verify(path, first, second):
    candidates = {m:[] for m in (PATTERN, ALTERNATIVE)}
    for line in Path(path).read_text().splitlines():
        n, m = map(int,line.split())
        assert 1 <= n <= 2*END and m in candidates
        if all(fmpz(n+v).is_prime() for v in values(m,8)):
            candidates[m].append(n)
    for m, entries in candidates.items():
        assert sorted(entries)==first[m]+second[m]
    print("Both masks verified on both intervals")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    check, combined, *extended = sys.argv[1:]
    baseline = [int(s.split()[1]) for s in Path(combined).read_text().splitlines()]
    score({m:sum(b&m==m for b in baseline) for m in (PATTERN, ALTERNATIVE)},ratios(4))
    weights = ratios(8)
    counts, first = scan(check,1,END)
    score(counts,weights)
    if extended:
        counts2, second = scan(check,END+1,2*END)
        score(counts2,weights)
        score(counts+counts2,weights)
        verify(*extended,first,second)
