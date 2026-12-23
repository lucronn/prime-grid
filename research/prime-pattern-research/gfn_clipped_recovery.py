"""Recovery, first-prime risk, and exact prefix lengths for the clipped two-row plan."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from hashlib import sha256
from math import comb, factorial

import numpy as np
from flint import fmpz

import gfn_clipped as grid
import gfn_clipped_pool as check
import gfn_discovery as discovery
import gfn_length_price as lengths
import gfn_retry_pool as pool
from gfn_bases import L, YEAR
from gfn_rectangle import HEIGHT
from structure import progression_primes


MIXED = HEIGHT-grid.SHIFT*L-1
PLAIN = grid.SHIFT*L-1
QUOTAS = {1_682_284: 221_563_021_965_497, 1_699_593: 223_840_147_462_223}
DIGEST = "a285ac3a81fc2ad138611470275c563bd1efdb514d955e566951077e7b25a1d5"


def tail(trials, probability, slots):
    """Bracket a binomial upper tail by 8 terms and a geometric remainder."""
    k = slots+1
    assert k+8 < trials
    odds = probability/(1-probability)
    mass = comb(trials, k)*probability**k*(1-probability)**(trials-k)
    lower = D(0)
    for j in range(k, k+8):
        lower += mass
        mass *= odds*(trials-j)/(j+1)
    ratio = odds*(trials-k-8)/(k+9)
    assert 0 < ratio < 1
    return lower, lower+mass/(1-ratio)


def small():
    count = 0
    for trials in (16, 24, 36, 48):
        for probability in (D(".01"), D(".08"), D(".20")):
            for slots in range(1, trials-9):
                lower, upper = tail(trials, probability, slots)
                exact = sum(comb(trials, j)*probability**j*(1-probability)**(trials-j)
                            for j in range(slots+1, trials+1))
                assert lower <= exact <= upper+D("1e-50")
                count += 1
    print("Small binomial brackets", count)


def pressure(jobs, retries, slots, mean, faults):
    intervals = discovery.INTERVALS*jobs
    trials = intervals+retries
    p = 1-(-mean).exp()
    r = 2//faults+1
    q = mean**r/factorial(r)
    # Before the first overload, each rejected attempt on this prime has an incident.
    first = discovery.INTERVALS*q*sum(p**i for i in range(discovery.ATTEMPTS))
    quarantined = intervals*p**discovery.ATTEMPTS
    lower, upper = tail(trials, q, slots)
    return first, quarantined, lower, upper


def caps(jobs):
    # Search only above the binomial means. The check on one fewer slot uses
    # the same candidate-specific cap rule, including the freed clean retries.
    for slots in range(25, discovery.RESERVE+1):
        reserved = slots*(discovery.ATTEMPTS-1)
        retries = check.retry_limit(jobs, reserved=reserved)
        first, quarantine, _, upper = pressure(jobs, retries, slots, check.ONE, 1)
        if first+quarantine+upper < check.RISK:
            break
    else:
        raise ArithmeticError("no sufficient capacity")
    previous = check.retry_limit(jobs, reserved=reserved-7)
    previous_lower = pressure(jobs, previous, slots-1, check.ONE, 1)[2]
    assert previous_lower > check.RISK
    print("Slots, total retries, attempts, previous lower", slots, retries,
          discovery.INTERVALS*jobs+retries, float(previous_lower))
    for mean, faults in ((check.ONE, 1), (check.TWO, 2)):
        first, quarantine, _, upper = pressure(jobs, retries, slots, mean, faults)
        total = first+quarantine+upper
        assert total < check.RISK-D("1e-10")
        print("Faults, first prime, eight failures, overload tail, total", faults,
              *map(float, (first, quarantine, upper, total)))
    p = 1-(-check.ONE).exp()
    print("Adjacent exponents", *(float(check.bernstein(jobs, j, p, reserved=reserved))
                                  for j in (retries-1, retries)))
    return slots, retries


def steps():
    primes = progression_primes(2*L, 1 << 32)
    assert len(primes) == 44 and all(fmpz(q).is_prime() for q in primes)
    live = grid.survivors(primes)
    assert sha256(live.astype("<u4", copy=False).tobytes()).hexdigest() == DIGEST
    subset = live[-max(QUOTAS):].astype(np.int64)
    del live
    prefix = lengths.lengths(subset, limit=MIXED)
    results = {}
    for jobs, target in QUOTAS.items():
        count = int(prefix[-jobs:].sum())
        assert count == target
        results[jobs] = count
        print("Quota, minimum D, minimum steps, steps charged, removed", jobs,
              subset[-jobs], prefix[-jobs], count, jobs*MIXED-count)
    return results


def compare(prices, jobs, counts, allowances, checks, generic, phase):
    slots, retries = allowances
    old_j = check.retry_limit(jobs, reserved=7*discovery.RESERVE)
    fixed = check.screening(78)+prices.fixed
    initial, retry = prices.split(checks)
    high = MIXED*phase[0]+PLAIN*phase[1]
    floor = (prices.fast-pool.SETUP)/D("1.1")
    transfer = jobs*(floor-high)
    shorter = (jobs*MIXED-counts)*phase[0]
    assert min(transfer, shorter) > 0

    def matched(reserve, limit):
        return (jobs*initial+limit*retry+2*reserve*generic+fixed)/YEAR

    old, revised = matched(discovery.RESERVE, old_j), matched(slots, retries)
    total = revised-(transfer+shorter)/YEAR
    print("Matched old, resized, phase reduction, length reduction, total, saved %, ratio",
          *(round(x, 8) for x in (old, revised, transfer/YEAR, shorter/YEAR,
                                   total, 100*(1-total/old), old/total)))
    for premium in (D("1.01"), D("1.05")):
        job = premium*(pool.SETUP+floor+checks.initial)
        extra = pool.SETUP+prices.retry*D("1.05")+premium*checks.repeat
        before = (jobs*job+pool.RETRIES*extra+2*discovery.RESERVE*generic+fixed)/YEAR
        after = (jobs*job+retries*extra+2*slots*generic+fixed)/YEAR
        full = after-premium*(transfer+shorter)/YEAR
        print("Proportional premium, control, resized, with lengths", premium,
              *(round(x, 8) for x in (before, after, full)))
        if jobs == min(QUOTAS) and premium == D("1.01"):
            assert abs(before-D("113260.32")) < D(".01") and before-after >= 100
    a, b = prices.split(checks, True)
    stress = (jobs*a+retries*b+2*slots*generic*D("1.10")+fixed-transfer-shorter)/YEAR
    print("Length price with 10% higher checks and added replays", round(stress, 8))


def run():
    small()
    prices = check.receipts()
    with redirect_stdout(None):
        phase = lengths.budget.two_term_rates()
        initial, _, _, worst = discovery.checks(126)
    direct = check.Checks("Two direct", check.upward(initial), check.upward(worst))
    generic = (prices.fixed-3600-100*YEAR-41*3_045_904)/82
    assert abs(generic-D("4126736.0389843317")) < D("1e-20")
    counts = steps()
    for law in (check.Terms(), check.STRESS):
        jobs, before, score = check.terms(78, law)
        print("Jobs and scores", jobs, round(before, 13), round(score, 13))
        compare(prices, jobs, counts[jobs], caps(jobs), direct, generic, phase)
    jobs = max(QUOTAS)
    nominal = min(QUOTAS)
    print("Stress, nominal slots with resized retries, overload lower",
          float(pressure(jobs, check.retry_limit(jobs, reserved=7*38), 38, check.ONE, 1)[2]))
    assert check.retry_limit(nominal, reserved=7*38) < check.retry_limit(jobs, reserved=7*38)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with localcontext() as context:
        context.prec = 55
        run()
