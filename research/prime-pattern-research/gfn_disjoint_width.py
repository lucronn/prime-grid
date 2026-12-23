"""Check the importance of shorter jobs in the old 79-bit GFN peak comparison."""

from bisect import bisect_right
from decimal import Decimal as D, localcontext
from hashlib import sha256
from itertools import accumulate
from random import Random

import gmpy2 as mp
import numpy as np
from flint import fmpz

import gfn_doubled_order as grid
import gfn_scalar_joint as joint
import gfn_survival_product as units
from gfn_bases import YEAR
from gfn_class_screen import first_strikes
from gfn_disjoint_grid import campaign
from gfn_height_gain import SPAN
from gfn_valuation_order import STEP


TRIALS = 32_768
SCALE = 10**10
MIXED = 62_248_931
PLAIN = 61_468_673
BLOCK = 4096


def discount_table():
    values, bins, *_ = joint.population()
    primes = grid.progression_primes(2*grid.L, 1 << 40)[24:]
    assert units.covariance([q >> 24 for q in primes], multiplier=1) < D(".38")
    first, hits = first_strikes(values, primes, grid.LEFT, grid.RIGHT)
    mask = first == 0
    live = values[mask]
    digest = joint.policy.digest(live)
    assert len(live) == 3_686_391 and digest == "31c2820d87774de7ddf548a016772c42cb4ce2ba1e51b90604078098090d3bb7"
    print("Old hits before row exclusions, live at 40, digest", hits, len(live), digest)
    m, p = joint.columns.prior()[0]
    valuations = np.bitwise_count((live & -live)-1).astype(np.int32)
    stride = int(valuations.max())+1
    codes = stride*bins[mask].astype(np.int32)+valuations
    counts = np.bincount(codes)
    table = np.zeros(len(counts), dtype=np.int64)
    for index in np.flatnonzero(counts).tolist():
        b, v = divmod(index, stride)
        # The old 16 s bin is an upward rounding. Drop one extra step
        # if the positive lower endpoint is within 1e-30 of an integer.
        lower = max(0, int((D(STEP*(b-1))-v*grid.L*(p-m))/m-D("1e-30")))
        gap = SPAN-lower+155
        assert 155 <= gap <= SPAN+155
        table[index] = gap*MIXED+v*grid.L*(MIXED-PLAIN)
    weights = table[codes]
    mass = sum(int(w)*int(c) for w, c in zip(table, counts, strict=True))
    squares = sum(int(w)**2*int(c) for w, c in zip(table, counts, strict=True))
    return live, weights, mass, squares


def sample(live, weights, mass):
    # Each block fits int64. The cumulative mass over blocks needs Python integers.
    assert weights.min() > 0 and int(weights.max())*BLOCK < 1 << 63
    within = np.zeros(((len(weights)+BLOCK-1)//BLOCK, BLOCK), dtype=np.int64)
    within.ravel()[:len(weights)] = weights
    within.cumsum(axis=1, out=within)
    ends = list(accumulate(map(int, within[:, -1])))
    assert ends[-1] == mass
    rng = Random(20261222483)
    digest = sha256()
    survived = tested = 0
    for _ in range(TRIALS):
        rank = rng.randrange(mass)
        block = bisect_right(ends, rank)
        residual = rank-(ends[block-1] if block else 0)
        index = BLOCK*block+int(within[block].searchsorted(residual, side="right"))
        d = int(live[index])
        digest.update(d.to_bytes(4, "little"))
        odd = d//(d & -d)
        for _ in range(39):
            tested += 1
            base = 1 << rng.randrange(16, 55)
            k = rng.randrange(base, 2*base)
            if rng.randrange(k) >= base:
                continue
            q = (k << 24)+1
            if mp.jacobi(q, odd) == 1-2*(k & 1) and fmpz(q).is_prime():
                break
        else:
            survived += 1
    assert digest.hexdigest() == "cca325a9bfebbf177075ed3e4b8ccf5d6d254808592d64e9d3af4cab25e1b5fd"
    print("Sample size, proposals, no matches, sampled D digest", TRIALS, tested, survived, digest.hexdigest())
    return survived


def width_check():
    live, weights, mass, squares = discount_table()
    survived = sample(live, weights, mass)
    upper = units.interval(survived, TRIALS)[1]
    correction = D(78)/(38**2*D(2).exp())+D("1e-30")
    mean = D(mass)*(upper+correction)/(SCALE*YEAR)
    variance = D(squares)/(D("2.48")*(SCALE*YEAR)**2)
    tail = (99*variance).sqrt()
    print("Total discount through 40, KL upper, correction, expected ceiling, 99% extra and sum",
          *(round(x, 10) for x in (D(mass)/(SCALE*YEAR), upper, correction, mean, tail, mean+tail)))
    margins = campaign(16_857)
    print("Conditional residual margins", *(round(m-mean-tail, 8) for m in margins))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable population and interval checks")
    with localcontext() as ctx:
        ctx.prec = 60
        width_check()
