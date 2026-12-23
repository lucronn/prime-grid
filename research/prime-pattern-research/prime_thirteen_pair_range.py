"""Compare both 2**34 scans and independently reconstruct every marked position."""
from collections import Counter
from pathlib import Path
import sys

from flint import fmpz
from prime_thirteen_directions import windows
from prime_thirteen_equal_gaps_all import GAP, SIZE, START, witness
from prime_thirteen_holdout_check import prime

UPPER = 1 << 34
SPAN = 12*GAP+6


def read(path):
    return sorted(tuple(map(int, line.split())) for line in Path(path).read_text().splitlines())


def diagonals(group):
    scores = {}
    triples = []
    records = []
    by_height = {k: {} for k in range(1,13)}
    by_angle = {k: Counter() for k in range(1,13)}
    for a, step in group:
        sites = {(i, j) for i in range(13) for j in range(-6, 7)
                 if fmpz(a+i*step+j).is_prime()}
        values = {a+i*step+j for i,j in sites}
        if all((r,0) in sites for r in range(13)):
            for x in (-6,-4,-2,2,4,6):
                for top in range(6):
                    rows = [top+i+5*j for i in range(3) for j in (0,1)]
                    if not all((r,x) in sites for r in rows):
                        continue
                    triples.append((a,step,x,top+1))
                    for rise in (-4,4):
                        if not all((r+rise,0) in sites for r in rows):
                            continue
                        start = a+top*step+x
                        shape = {start+i*step+j*5*step+k*(rise*step-x)
                                 for i in range(3) for j in range(2) for k in range(2)}
                        assert len(shape) == 12 and shape <= values and all(map(prime,shape))
                        records.append((a,step,x,top+1,rise))
        counts = []
        for dy, dx in [(2,-6), (3,-4)]:
            n = sum((r+dy,c+dx) in sites for r,c in sites)
            assert n == sum(p+dy*step+dx in values for p in values)
            counts.append(n)
        scores[a,step] = tuple(counts)
        for k, histogram in by_angle.items():
            for x in (-k,k):
                starts = {(i,j) for i,j in sites if (i+k,j+x) in sites}
                assert len(starts) == sum(p+k*step+x in values for p in values)
                histogram[len(starts)] += 1
                if (a,step,k,x) == (START,GAP,4,-4):
                    print("45 degree pairs", sorted((i+1, j, a+i*step+j, a+(i+k)*step+j+x)
                          for i,j in starts))
                    print("Successive pairs", sorted((i+1,j) for i,j in starts if (i+k,j+x) in starts))
        for k, results in by_height.items():
            for x in (-4,4):
                pairs = [(i,j) for i,j in sites if (i+k,j+x) in sites]
                assert len(pairs) == sum(p+k*step+x in values for p in values)
                results[a,step,x] = len(pairs)
                if (a,step,k) == (START,GAP,3):
                    print("Original at three rows, dx, total and central", x, len(pairs),
                          sum(j == 0 or j+x == 0 for i,j in pairs))
    print("Diagonal tests among", len(scores), "first and second",
          sum(x == 8 for x,y in scores.values()), sum(y == 8 for x,y in scores.values()),
          "both", [a for a,v in scores.items() if v == (8,8)])
    if len(scores) == 596:
        print("Two triplets",len(triples),triples)
        print("Twelve-mark blocks",len(records),records)
        print("45 degrees, peak and ties", [(k,max(h),h[max(h)]) for k,h in by_angle.items()])
        results = by_height[3]
        for x in (-4,4):
            hist = Counter(n for (_,_,dx),n in results.items() if dx == x)
            print("Direction, maximum, ties", x, max(hist), hist[max(hist)])
        print("At least eight", [(key,n) for key,n in results.items() if n >= 8])
        for k, results in by_height.items():
            hist = Counter(results.values())
            print("Rise, peak, ties, >=8, original left and right", k, max(hist),
                  hist[max(hist)], sum(n for v,n in hist.items() if v >= 8),
                  results[START,GAP,-4], results[START,GAP,4])


def check(hits, reference):
    assert len({row[0] for row in hits}) == len(hits)
    assert [(a, six) for a, two, six, vertical, total, centers in hits] == reference
    for a, two, six, vertical, total, centers in hits:
        assert 7 <= a <= UPPER-SPAN and six >= 13
        assert witness(a) == (total, six, centers, two, vertical)
    print("Placements", UPPER-SPAN-6)
    for end in (SIZE, 1 << 31, 1 << 32, 1 << 33, UPPER):
        inside = [row for row in hits if row[0]+SPAN <= end]
        print("Upper, hits, counts by gap six", end, len(inside),
              sorted(Counter(row[2] for row in inside).items()))
    extra = [row for row in hits if row[0]+SPAN > SIZE]
    print("Extension maxima for twin, six, vertical, prime, centers",
          [max(row[i] for row in extra) for i in range(1,6)])
    print("Extension with 35 or more primes", [row for row in extra if row[4] >= 35])
    print("Extension with both horizontal totals", [row for row in extra if row[1:3] == (7,13)])
    print("Extension closest by sum of absolute differences",
          sorted((abs(t-7)+abs(s-13)+abs(v-19), a,t,s,v) for a,t,s,v,_,_ in extra)[:5])
    assert [row for row in hits if row[1:4] == (7,13,19)] == [(START,7,13,19,35,13)]
    assert [row[0] for row in hits if row[5] == 13] == [START]
    print("Vertical + six", [row for row in hits if row[2:4] == (13,19)])
    diagonals(windows())
    diagonals((row[0],GAP) for row in hits)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check(read(sys.argv[1]), read(sys.argv[2]))
