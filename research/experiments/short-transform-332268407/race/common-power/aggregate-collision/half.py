"""Ceiling for a one-sided aggregate screen on a uniformly random half-batch.

Assume a prime j exists in the parent pool. Given only the size and all
elementary symmetric residues modulo (6*A*2^m)^2, a rejection must exclude
every possible exchange {a,h} -> {j,b} that leaves those data unchanged.
"""
from fractions import Fraction
import json
from math import prod
import sys

import numpy as np

from verify import FACTORS, HERE, RESULT, check, digest
from pool import COUNT

OUTPUT = HERE/"half.json"


def analyze():
    result = json.loads(RESULT.read_bytes())
    raw = FACTORS.read_bytes()
    check(digest(raw)==result["factors_sha256"], "factor list changed")
    c = np.unique(np.frombuffer(raw, "<u4")[::2]).astype(np.int64)
    check(digest(c.astype("<u4").tobytes())==result["indices_sha256"], "indices changed")
    n = len(c)+result["collisions"]["total"]
    check(n%2==0, "unequal halves")
    r, radius, depth = 84, 49152, 224
    # At either boundary there are already r anchors. An interior window
    # with <r anchors would leave c[i+r]-c[i] >= 2*radius+2 for some i.
    left = int(c[r-1])
    right = COUNT-1-int(c[-r])
    span = int(np.max(c[r:]-c[:-r]))
    check(max(left,right)<=radius and span<=2*radius+1, "insufficient anchors")
    hist = np.zeros(radius+1, dtype=np.int64)
    for k in range(1,depth+1):
        d = c[k:]-c[:-k]
        hist += np.bincount(d[d<=radius], minlength=radius+1)
    edges = int(hist[1:].min())
    # A fixed nonzero translation on a finite integer set gives disjoint
    # paths. Removing r anchors costs at most 2r edges. Every remaining
    # path has a matching of at least half its edges, by alternating edges.
    matching = (edges-2*r+1)//2
    check(matching>0, "insufficient disjoint pairs")
    # With iid fair inclusion, j must be absent. If any anchor is present,
    # take the first such anchor; each disjoint pair has success chance 1/4.
    iid = (Fraction(1,2**r)+Fraction(3,4)**matching)/2
    # Each rejecting path fixes at most t bits. Its exact-half probability
    # is at most (n/2)^t/(n)_t even when the chosen bits are adaptive.
    t = 1+r+2*matching
    correction = Fraction(n**t,prod(range(n-t+1,n+1)))
    half = correction*iid
    check(half < Fraction(7,10**26), "check upper bound")
    return dict(size=n, half=n//2, anchors=r, radius=radius, left=left, right=right,
                max_span=span, rank_cutoff=depth, minimum_edges=edges,
                minimum_at=int(hist[1:].argmin()+1), counts_sha256=digest(hist.astype("<u4").tobytes()),
                matching=matching, bits=t, iid=float(iid), correction=float(correction),
                uniform_half=float(half))


if __name__ == "__main__":
    check(sys.argv[1:] in ([],["--record"]), "use --record or no option")
    report = analyze()
    if sys.argv[1:]:
        with OUTPUT.open("x") as out:
            json.dump(report,out,indent=2)
            out.write("\n")
    check(json.loads(OUTPUT.read_bytes())==report, "changed checks")
    print(report)
