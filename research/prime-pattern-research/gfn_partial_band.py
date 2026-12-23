"""Price a fixed prefix of the 78-bit band and test it on independent samples."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from hashlib import sha256
from math import log, prod, sqrt
from random import Random

from flint import fmpz
from gmpy2 import gcd, mpz, powmod
import numpy as np

import gfn_clipped as grid
import gfn_clipped_pool as pool
import gfn_clipped_recovery as recovery
import gfn_position_gate as gate
import gfn_rectangle as rectangle
import gfn_trimmed as trim
from gfn_bases import DEBIT, FLOOR, L, YEAR
from gfn_joint_quota import BAND, Terms
from structure import primes_through, progression_primes


K = 1 << 54
LIVE = 5_588_809
DROPPED = 436
GRID = 256
POSITIONS = 8192
LAWS = (Terms(), pool.STRESS)


def tariff(ratio):
    # Fractional savings omit the entire direct confirmation charge.
    raw = 4*D(str(BAND))*grid.AXES*K/((1 << 38)*YEAR)
    return raw*(D(".25")+D(".80")*ratio)


def slope():
    kept, calls, _ = pool.SAMPLES[78]
    adjusted = calls-21*DROPPED*trim.PASSED[-1]
    return tariff(D(adjusted)/(kept*gate.bounded.BASE))


def depth(index):
    return 77+(1+D(index)/GRID).ln()/D(2).ln()


def attempts(n):
    return pool.retry_limit(n, reserved=7*trim.SLOTS)


def pressure(n):
    cap = attempts(n)
    bounds = []
    for mean, severity in ((pool.ONE, 1), (pool.TWO, 2)):
        first, blocked, _, overflow = recovery.pressure(n, cap, trim.SLOTS, mean, severity)
        bounds.append(first+blocked+overflow)
    assert max(bounds) <= pool.RISK
    return max(bounds)


def envelope(law, base_jobs, job, retry):
    """Upper bound on possible saving over all real cutoffs, including between grid points."""
    c = D(str(law.supply))*32*LIVE
    k = D("1.781072417990198")*D(str(law.rate))/rectangle.HEIGHT
    need = FLOOR+law.debits*DEBIT+pool.LOOKUP_RISK
    incident = 1-(-pool.ONE).exp()
    per_extra = (job+retry*318*incident/(1-incident))/YEAR
    ln2 = D(2).ln()
    tariff_upper = slope()
    best = D(0)
    for j in range(GRID):
        low, high = 77+D(j)/GRID, 77+D(j+1)/GRID
        hazard = -(1-k*high).ln()/high

        def optimistic(z):
            gap = c-z
            loss = ((gap*gap+law.spread*c*low).sqrt()-gap)/2
            return (1-(-hazard*z).exp())*(1-loss/z)

        a, b = D(130_000_000), D(134_000_000)
        assert b < c and optimistic(a) < need < optimistic(b)
        while b-a > D(".0001"):
            z = (a+b)/2
            if optimistic(z) < need:
                a = z
            else:
                b = z
        # Use a little less than the lower endpoint and take both ends of a tangent.
        z = a-D(".001")
        assert optimistic(z) < need-D("1e-15")
        mid = (low+high)/2
        power = ((mid-77)*ln2).exp()
        gain = tariff_upper*(2-power)-per_extra*(z/mid-base_jobs)+retry/YEAR
        derivative = -tariff_upper*ln2*power+per_extra*z/(mid*mid)
        best = max(best, gain+abs(derivative)*(high-low)/2)
    return best+D(".000001")


def choose():
    with redirect_stdout(None):
        prices = pool.receipts()
    job, retry, _ = trim.job_prices(prices)
    years = []
    print("Full final-band price excluding confirmation years", slope())
    for law in LAWS:
        _, _, bill = trim.budget(prices, law)
        offers = []
        for i in range(GRID+1):
            n, before, score = rectangle.quota(depth(i), law, LIVE, extra_debit=pool.LOOKUP_RISK)
            price = bill(n, trim.SLOTS)-DROPPED*trim.credit()-slope()*(GRID-i)/GRID
            offers.append((price, n, before, score))
        assert all(x[1] >= y[1] for x, y in zip(offers, offers[1:]))
        full, jobs, _, _ = offers[-1]
        best = min(range(GRID+1), key=lambda i: offers[i][0])
        bound = envelope(law, jobs, job, retry)
        assert full-offers[best][0] < bound
        print("Endpoints n77, n78, risk at n77", offers[0][1], jobs, float(pressure(offers[0][1])))
        print("Original, best index, saved, continuous ceiling", round(full, 8), best,
              round(full-offers[best][0], 8), round(bound, 8))
        years.append(offers)
    chosen = max(range(GRID+1), key=lambda i: min(o[-1][0]-o[i][0] for o in years))
    assert 0 < chosen < GRID
    retained = K*chosen//GRID
    assert retained % gate.BLOCK == 0
    skipped = slope()*(GRID-chosen)/GRID
    print("Cut, b, retained positions, end k exclusive, saved screen years",
          chosen, round(depth(chosen), 12), retained, K+retained, round(skipped, 8))
    savings = []
    for offers in years:
        total, n, before, score = offers[chosen]
        full = offers[-1][0]
        saved = full-total
        assert saved >= 25
        print("Jobs, prior, score, cap, risk, years, saving, percent, speedup, break-even surcharge %",
              n, round(before, 13), round(score, 13), attempts(n), float(pressure(n)),
              *(round(y, 8) for y in (total, saved, 100*saved/full, full/total, 100*saved/skipped)))
        savings.append(saved)
    return chosen, savings


def cost_control(cut, savings):
    left, right = grid.axes()
    with redirect_stdout(None):
        codes, _, seeds, nodes = gate.bounded.schedule(left, right)
    _, full, batches, max_power = gate.costs(78, codes, seeds, nodes, len(left), len(right))
    full -= 21*DROPPED
    assert (full, batches, max_power) == (72158, 23, 108)
    mask = prod(map(mpz, primes_through(8192)[1:]))
    rng = Random(20261221469)
    split = K+cut*K//GRID
    upper_count = lower_count = 0
    for a, b in ((K, split), (split, 2*K)):
        digest = sha256()
        kept = passed = prime = tried = work = 0
        while kept < POSITIONS:
            k = rng.randrange(a, b)
            q = (k << 23)+1
            tried += 1
            if gcd(q, mask) != 1:
                continue
            kept += 1
            digest.update(k.to_bytes(8, "little"))
            work += 17+gate.h(k)
            if powmod(2, k << 22, q) == 1:
                passed += 1
                prime += int(fmpz(q).is_prime())
                work += full-17+batches*gate.h(2*k-1)
        print("Interval start, proposed, kept, Euler, primes, mean products, digest",
              a, tried, kept, passed, prime, round(work/kept, 7), digest.hexdigest())
        if a == K:
            upper_count = passed
        else:
            lower_count = prime
    for risk in (D(".05"), D("1e-8")):
        radius = ((2/risk).ln()/(2*POSITIONS)).sqrt()
        low = max(D(0), D(lower_count)/POSITIONS-radius)
        high = min(D(1), D(upper_count)/POSITIONS+radius)
        floor = tariff((17+54+low*(full-17+54*batches))/gate.bounded.BASE)
        ceiling = tariff((17+max_power+high*(full-17+(max_power+2)*batches))/gate.bounded.BASE)
        lower_saving = min(savings)+(floor-slope())*(GRID-cut)/GRID
        upper_cost_saving = min(savings)-(ceiling-slope())*cut/GRID
        print("Risk, radius, lower skipped and upper retained whole-band rates, worst net savings",
              risk, *(round(y, 8) for y in (radius, floor, ceiling, lower_saving, upper_cost_saving)))
        if risk == D(".05"):
            assert lower_saving > 0


def sample(primes):
    left, right = grid.axes()
    with redirect_stdout(None):
        live = grid.survivors(primes[:44])
        program = gate.bounded.schedule(left, right)
        costs = trim.grades(left, right, program, live)
    assert sha256(live.tobytes()).hexdigest() == recovery.DIGEST
    removed = {x for degree, x in costs[:DROPPED]}
    frame, old = trim.pilot_frame(live, removed, LIVE, right)
    assert sha256(frame.tobytes()).hexdigest() == (
        "457c6536df92ca5c6e5fbaacf483b0db7f0740fbcac4832c6ce520f6be8e1515")
    fresh = np.delete(frame, old)
    assert len(fresh) == LIVE-3714-4096
    indices = Random(20261221470).sample(range(len(fresh)), 4096)
    return fresh[indices].astype(np.uint64), len(fresh)


def pilot(cut):
    primes = progression_primes(2*L, 1 << 40)
    assert len(primes) == 9748 and all(fmpz(q).is_prime() for q in primes)
    ds, size = sample(primes)
    marks = rectangle.pilot(ds, primes[44:], grid.SHIFT)
    radius = sqrt(log(80)/(2*len(marks)))
    for bits in (36, 40):
        start = 1 << (bits-24)
        end = start+start*cut//GRID
        b = float(depth(cut))-(78-bits)
        eligible = [q for q in primes[44:] if (q >> 23) < end]
        local = prod(1-L/(q-1) for q in eligible)
        whole = prod(1-L/(q-1) for q in primes[44:] if (q >> 23) < 2*start)
        live = np.count_nonzero((marks == 0) | (marks >= end))
        extra = np.count_nonzero((marks >= end) & (marks < 2*start))
        lower = (live/len(marks)-radius)*size/LIVE
        upper = 1-(1-live/len(marks)-radius)*size/LIVE
        print("Partial b, exclusive k, primes, kept, extra, observed, local, delta, prior, full limits",
              round(b, 10), end, len(eligible), live, extra, live/len(marks),
              local, local-whole, 32/b, lower, upper)
        assert lower >= .90*32/b


def run():
    cut, savings = choose()
    cost_control(cut, savings)
    pilot(cut)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with localcontext() as context:
        context.prec = 55
        run()
