"""Recheck the 79-bit inventory and width floors conditional on the new 46-bit census."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from hashlib import sha256
from math import floor
from random import Random

from flint import fmpz
import gmpy2 as mp
import numpy as np

import gfn_cyclic_cap as cyclic
import gfn_progression_gram as gram
from gfn_progression_budget import discounts
from gfn_shift_four import PLAN


# Measured on the exact prefixes, see gfn_wave_transfer.py.
SURVIVORS = (434726, 869509, 1304368, 1738796, 2173927, 2608268, 3042741, 3129803)
MINIMUM = 430000
FIRST = 1 << 22
CAP_RISK = D("1e-10")


def sample():
    rng = Random(202612212824)
    wheel = gram.wheel()
    turns = [(base, m) for base, m in gram.strata(True)[0] if base >= FIRST]
    assert len(turns) == 33
    factor = min(base//m for base, m in turns)
    positions = []
    for _ in range(gram.DRAWS):
        base, m = rng.choice(turns)
        residue = rng.choice(wheel)
        k = base+(residue-base) % gram.PERIOD+gram.PERIOD*rng.randrange(m)
        if k < 2*base and rng.randrange(k) < factor*m and fmpz((k << 24)+1).is_prime():
            positions.append(k)
    assert all(mp.is_prime((k << 24)+1) for k in positions)
    ks = np.array(positions, dtype="<u8")
    ranks = np.random.default_rng(202612212825).integers(0, gram.POPULATION, gram.ROWS, dtype="<u4")
    with redirect_stdout(None):
        rows = gram.census()[:gram.POPULATION][ranks]
    stats = gram.sample(ks, rows.tolist(), True)[79]
    print("Factor, count, negative, positive, paired squares", factor, *stats)
    print("SHA256 k, ranks, D", *(sha256(values).hexdigest() for values in (ks, ranks, rows)))
    return stats, D(len(turns)*gram.ALLOWED)/factor


def rates(stats, scale):
    m, negative, positive, squares = stats
    mass = [scale*gram.endpoint(D(m)/gram.DRAWS, gram.DRAWS, high) for high in (False, True)]
    second = gram.endpoint(D(squares)/(m*m*(gram.ROWS//2)), gram.ROWS//2, True)
    stake = D(".05")
    share = D(MINIMUM)/gram.POPULATION

    def deviation(count):
        bias = gram.endpoint(D(count)/(gram.ROWS*m), gram.ROWS, True)
        cost = (-stake*bias+((1-stake).ln()+stake)*second.sqrt())/share
        return (1-(cost+gram.RISK.ln()/m).exp())/(2*stake)

    low, high = deviation(negative), deviation(positive)
    survival = (-mass[1]*(D(".5")+high)-D(1)/(2*(FIRST-1))).exp()
    removal = (1-2*low)*(1-(-mass[0]/2).exp())
    print("Mass, paired upper, lower/upper losses, survival and removal floors",
          *(round(x, 14) for x in (*mass, second, low, high, survival, removal)))
    return survival, removal


def cap(count, removal):
    if count < MINIMUM:
        return count
    variance = D(".505")*count
    step = D(count)/FIRST
    level = -CAP_RISK.ln()
    mean = count*(1-removal)
    z = level*step/3
    limit = floor(mean+z+(z*z+2*variance*level).sqrt())
    delta = limit+1-mean
    assert delta > 0 and delta**2 > 2*level*(variance+step*delta/3)
    return limit


def check(survival, removal):
    assert (1+D(34912)/(FIRST-1))/2 < D(".505")
    assert PLAN.variance == 1 and min(SURVIVORS) >= MINIMUM
    margins = [survival*n-PLAN.alpha*c for n,c in zip(SURVIVORS, PLAN.counts, strict=True)]
    suffixes = [cap(SURVIVORS[-1]-n, removal) for n in SURVIVORS[:-1]]
    print("Mean margins", *(round(m, 4) for m in margins))
    print("Suffix caps", *suffixes)
    with redirect_stdout(None):
        widths, old, _, _, _ = cyclic.schedule_inputs()
    assert min(margins) > 0
    for jobs in (1_570_382, 1_586_320):
        previous = discounts(jobs, widths, old, [])[0]
        current = discounts(jobs, widths, suffixes, [])[0]
        print("Paid, old width, new width, additional bit credit", jobs, previous, current,
              current-previous)
        assert current >= previous
    # Seven early sample bounds, four per later region and the retained count tails.
    assert 7*gram.RISK+8*gram.RISK+(6+4)*CAP_RISK <= D("2e-8")
    print("Same prefix floors and width credits supported")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable supply checks")
    with localcontext() as context:
        context.prec = 60
        check(*rates(*sample()))
