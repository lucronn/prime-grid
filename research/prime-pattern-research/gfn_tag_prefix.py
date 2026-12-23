"""Replay the 44-bit prefix and a conditional 60-bit aggregate budget."""

from decimal import Decimal as D, ROUND_FLOOR, localcontext
from fractions import Fraction
from hashlib import sha256
from math import floor
from random import Random

from flint import arb, ctx, fmpz
import gmpy2 as mp
import numpy as np

import gfn_progression_gram as gram
import gfn_single_tag as single
from gfn_matched_overhead import costs
from gfn_progression_price import EARLY
from gfn_shift_four import SIZE, axis


YEAR = 31_557_600
START = 1 << 20
STOP = 1 << 36
PROPOSALS = 1 << 18
ROWS = 1 << 15
MINIMUM = 2_900_000
TAG_LOSS = D(".000085955")
SAMPLE_LOSS = D("5e-9")
CAP_RISK = D("1e-10")
TRIAL_SECONDS = D("9.50")


def measure():
    """Sample harmonic progression primes and uniform raw pair occurrences."""
    left, _ = axis(237377, 247389)
    right, _ = axis(219468, 228725)
    table = gram.wheel()
    turns, factor = gram.strata(True)
    turns = [(base, count) for base, count in turns if START <= base < STOP]
    assert len(turns) == 16 and factor == min(base//count for base, count in turns)
    rng = Random(20261229181)
    retained = []
    for _ in range(PROPOSALS):
        base, count = rng.choice(turns)
        residue = rng.choice(table)
        k = base+(residue-base) % gram.PERIOD+gram.PERIOD*rng.randrange(count)
        if k < 2*base and rng.randrange(k) < factor*count and fmpz((k << 24)+1).is_prime():
            retained.append(k)
    assert all(mp.is_prime((k << 24)+1) for k in retained)
    ks = np.asarray(retained, dtype="<u8")
    indices = np.random.Generator(np.random.PCG64(20261229182)).integers(0, SIZE, (ROWS, 2))
    rows = [left[i]*right[j] for i, j in indices]
    print("Accepted k and pair indices, LE u64 SHA-256", sha256(ks).hexdigest(),
          sha256(indices.astype("<u8")).hexdigest())
    # In early mode the sampler uses every supplied column as one panel.
    stats = gram.sample(ks, rows, True)[79]
    print("Count, negative, positive and paired sums", stats)
    assert stats == (22758, 1998854, 1945332, 375299028)
    # Independent Euler powers check the original whole-base sign at both ends.
    for d in rows[:16]+rows[-16:]:
        for k in retained[:32]+retained[-32:]:
            q = (k << 24)+1
            assert pow(16*d, (q-1)//2, q) == mp.jacobi(d, q) % q
    return stats, D(len(turns)*gram.ALLOWED)/factor


def removal_bound(stats, scale):
    """Use the worst-subset Gram inequality on all 2,400² raw pairs."""
    m, negative, _, pair = stats
    mass = scale*gram.endpoint(D(m)/PROPOSALS, PROPOSALS, False)
    bias = gram.endpoint(D(negative)/(m*ROWS), ROWS, True)
    second = gram.endpoint(D(pair)/(m*m*(ROWS//2)), ROWS//2, True)
    rho = D(MINIMUM)/(SIZE*SIZE)
    a = D(".10")
    log_floor = (-a*bias+((1-a).ln()+a)*second.sqrt())/rho
    shortfall = (1-(log_floor+gram.RISK.ln()/m).exp())/(2*a)
    removal = (1-2*shortfall)*(1-(-mass/2).exp())
    assert 0 < shortfall < D(".5") and 4*gram.RISK+2*CAP_RISK <= SAMPLE_LOSS
    print("H low, bias upper, second moment upper, shortfall and removal",
          *(round(t, 16) for t in (mass, bias, second, shortfall, removal)))
    return removal.quantize(D("1e-14"), rounding=ROUND_FLOOR)


def tag_bounds():
    """Both bounds apply to one shared random prime drawn after freezing the panel."""
    bits = single.HEIGHT//44-1
    population = Fraction(2**64-65, 64)
    original = single.INVENTORY*bits/(population-1)
    restricted = single.INVENTORY*(bits//56)/(population-2**56)
    assert original < Fraction(TAG_LOSS) and restricted < Fraction(".000002046533")
    print("Original and optional restricted tag risks", float(original), float(restricted))


def prefix(density):
    """Select a fixed prefix before any additional sieve outcomes."""
    p = single.nominal(single.HEIGHT, 44)*arb(str(density))
    required = arb(str(single.TARGET+TAG_LOSS+SAMPLE_LOSS))
    n = int(((1-required).log()/(1-p).log()).ceil().unique_fmpz())
    assert MINIMUM <= n <= single.INVENTORY
    gross = 1-(1-p)**n
    previous = 1-(1-p)**(n-1)
    assert previous < required <= gross
    debit = arb(str(single.LOSS+TAG_LOSS+SAMPLE_LOSS))
    print("Density, n, p, full occupancy, prefix occupancy, net n-1 and n", density, n,
          *(v.str(17) for v in (p, 1-(1-p)**single.INVENTORY, gross,
                                previous-debit, gross-debit)))
    return n


def survivor_cap(n, removal):
    """Bound the upper survivor tail under independent lifts across q."""
    assert (1+D(34912)/(START-1))/2 < D(".517")
    variance = D(".517")*n
    log_risk = -CAP_RISK.ln()
    z = D(n)*log_risk/(3*START)
    return floor(n*(1-removal)+z+(z*z+2*variance*log_risk).sqrt())


def compare(n, cap, bill, screen):
    free = YEAR-bill
    cutoff = (free-2*screen)/cap
    multiplier = free*(1-D(cap)/n)/screen
    print("Allowed seconds, full, prefix, 60 bits once, twice, break-even multiplier",
          *(round(v, 9) for v in (free/single.INVENTORY, free/n, (free-screen)/cap,
                                   cutoff, multiplier)))
    baseline = bill+n*TRIAL_SECONDS
    projected = bill+2*screen+cap*TRIAL_SECONDS
    print("At 9.50 s with doubled screen, matched years, sieved years, saving %, speedup",
          *(round(v, 9) for v in (baseline/YEAR, projected/YEAR,
                                   100*(1-projected/baseline), baseline/projected)))
    return cutoff > TRIAL_SECONDS and cap*100 <= 85*single.INVENTORY


def run():
    assert single.INVENTORY == 3_271_642 and single.TARGET-single.LOSS == D(".500087571661")
    tag_bounds()
    removal = removal_bound(*measure())
    early, _ = costs()
    assert early <= EARLY < early+D(".001")
    screen = EARLY*YEAR*(STOP-START)/((1 << 48)-256)
    print("Raw k, additional screen seconds once and twice", STOP-START,
          round(screen, 9), round(2*screen, 9))
    fees = list(single.proof_prices())
    for primary, retry, bill in fees:
        print("Primary, eight retries, base bill", *(round(v, 9)
              for v in (primary, 8*retry, bill)))
    passed = True
    for density in (D(1), D(".99")):
        n = prefix(density)
        cap = survivor_cap(n, removal)
        print("Cap, % fewer inputs than inventory and matched prefix", cap,
              round(100*(1-D(cap)/single.INVENTORY), 6), round(100*(1-D(cap)/n), 6))
        for _, _, bill in fees:
            passed &= compare(n, cap, bill, screen)
    print("Both annual sensitivity gates at both densities and prices", passed)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable sign and budget checks")
    with localcontext() as context, ctx.workprec(200):
        context.prec = 60
        run()
