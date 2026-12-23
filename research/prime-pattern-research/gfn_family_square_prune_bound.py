"""Disjoint column charges certify the cheapest small-prime deletions."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import accumulate
from math import ceil, prod
from pathlib import Path

from flint import arb, ctx

from gfn_family_square_census import MASKS, geometry
from gfn_family_square_prune_stock import BANDS, DRAWS, FIRST, SAMPLES, SELECTION
from gfn_family_square_sample_check import interval
from gfn_family_square_stock import variance_rate
from structure import primes_through


JOBS = 1_576_360
DEBIT = 5
ORIGINAL = 4_179_360
REDUCED = 3_684_621
RATE = Fraction("0.251428611")


def charges(path):
    data = path.read_bytes()
    assert sha256(data).hexdigest()==MASKS[40]
    rows, columns = geometry()
    live = [int.from_bytes(data[k:k+375], "little") for k in range(0, len(data), 375)]
    assert len(live)==len(rows) and sum(map(int.bit_count, live))==ORIGINAL
    protected = prod({r.m for r in rows})
    full, allocated = {}, {}
    taken = 0
    for p in reversed(primes_through(2017)):
        if protected%p==0:
            continue
        mask = sum(1<<j for j, y in enumerate(columns) if y%p==0)
        if mask:
            full[p] = mask
            allocated[p] = mask & ~taken
            taken |= mask
    assert len(full)==299 and sum(allocated.values())==taken

    def cost(mask):
        return sum((m & mask).bit_count() for m in live)

    ranked = sorted((cost(mask), p) for p, mask in full.items())
    lower = list(accumulate(sorted(map(cost, allocated.values())), initial=0))
    upper = list(accumulate((n for n, _ in ranked), initial=0))
    assert all(a<=b for a, b in zip(lower, upper, strict=True))
    last = next(k for k in range(len(lower)) if lower[k]!=upper[k])-1
    assert last==248
    support = 0
    for k, (count, p) in enumerate(ranked[:last], 1):
        assert not (support & full[p])
        support |= full[p]
        if k==105:
            kept = b"".join(j.to_bytes(2,"little") for j in range(len(columns))
                            if not (support>>j & 1))
            assert sha256(kept).hexdigest()==SELECTION
            assert cost(support)==lower[k]==ORIGINAL-REDUCED
            assert min(cost(allocated[q]) for _, q in ranked[k:])>=6379
            print("105 deletions, last dropped and first retained", count, ranked[k][0])
    print("Exact prefix, first unmatched bounds", last, lower[last+1], upper[last+1])
    return [ORIGINAL-u for u in upper[:last+1]]


def capacity(cells, mass):
    """Lower bound on the conditional mean and the largest quota at the chosen debit."""
    mean = cells*(-mass/cells).exp()
    floor = int(mean.floor().unique_fmpz())
    reserve = ceil(cells*RATE/(4*DEBIT))
    return floor, floor-reserve


def main(path):
    best = charges(path)
    hits = max(h for h, _ in SAMPLES)
    upper, _, _, floor = interval(hits, REDUCED, first=FIRST)
    assert (upper, floor)==(18_707, 1_680_656)
    start = 1<<FIRST
    assert variance_rate(start) <= RATE
    mass = arb(REDUCED*upper*BANDS*start)/(DRAWS*(start-1))
    assert capacity(REDUCED, mass)==(floor, 1_634_335)
    for inherited in (True, False):
        result = []
        for k in range(105, len(best)):
            cells = best[k]
            total = mass if inherited else mass*cells/REDUCED
            mean, limit = capacity(cells, total)
            result.append((k, cells, mean, limit))
        assert all(a[3]>b[3] for a, b in zip(result, result[1:]))
        j = next(i for i, row in enumerate(result) if row[3]<JOBS)
        assert j>0
        print("Inherited mass" if inherited else "Fixed fraction only",
              "cuts, stock, floor, allowed quota", result[j-1:j+1])


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("mask", type=Path)
    with ctx.workprec(192):
        main(parser.parse_args().mask)
