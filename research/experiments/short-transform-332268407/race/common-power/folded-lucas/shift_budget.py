"""Certified time allowances for two sequential shifted-pair screens."""

from fractions import Fraction
from itertools import combinations, product
import json
from math import ceil, prod
import sys
from time import perf_counter
from typing import NamedTuple

from flint import arb, ctx

from quantum import HERE, M, SIEVE, YEAR, lower_bound, model

PPB = 10**9
SCALE = 1 << 240
COMPOSITE = 670_000_000
ORDERS = (1, 2, 4)


class Rule(NamedTuple):
    gain: int
    loss: int
    reject: int
    accept: int
    rounds: int


def walk(rule, rate, upper):
    """Directed integer arithmetic. Charge acceptance and timeout a full run."""
    live = {0: SCALE}
    offset = PPB-1 if upper else 0
    accepted = 0
    moments = [0]*len(ORDERS)
    for step in range(1, rule.rounds+1):
        later = {}
        rejected = 0
        for score, weight in live.items():
            win = (weight*rate+offset)//PPB
            lose = (weight*(PPB-rate)+offset)//PPB
            high = score+rule.gain
            low = score-rule.loss
            if high >= rule.accept:
                accepted += win
            elif win:
                later[high] = later.get(high, 0)+win
            if low <= rule.reject:
                rejected += lose
            elif lose:
                later[low] = later.get(low, 0)+lose
        live = later
        for j, exponent in enumerate(ORDERS):
            moments[j] += rejected*step**exponent
    full = accepted+sum(live.values())
    for j, exponent in enumerate(ORDERS):
        moments[j] += full*rule.rounds**exponent
    return (accepted, *moments)


def walk_controls():
    """Enumerate complete bit strings, including the tails after a decision."""
    checks = 0
    for rule in (Rule(1, 5, 0, 6, 12), Rule(4, 11, -9, 16, 12)):
        for rate in (COMPOSITE, 791_599_999, 949_999_999):
            totals = [0]*4
            for bits in product((0, 1), repeat=rule.rounds):
                wins = sum(bits)
                weight = rate**wins*(PPB-rate)**(rule.rounds-wins)
                score, steps = 0, rule.rounds
                for step, win in enumerate(bits, 1):
                    score += rule.gain if win else -rule.loss
                    if score >= rule.accept:
                        totals[0] += weight
                        break
                    if score <= rule.reject:
                        steps = step
                        break
                for j, exponent in enumerate(ORDERS, 1):
                    totals[j] += weight*steps**exponent
            low = walk(rule, rate, False)
            high = walk(rule, rate, True)
            denominator = PPB**rule.rounds
            for a, exact, b in zip(low, totals, high):
                assert a*denominator <= exact*SCALE <= b*denominator
                checks += 1
    return checks


def seed_controls():
    """Interpolate the four unit high-bit increments on a reduced ring."""
    guard = 3*3
    modulus = 1 << (guard+3)
    checked = 0
    for ranks in combinations(range(16), 4):
        for i in ranks:
            others = [j for j in ranks if j != i]
            denominator = prod(i-j for j in others)
            low_bit = denominator & -denominator
            assert low_bit <= 1 << guard
            c = ((1 << guard)//low_bit)*pow(denominator//low_bit, -1, modulus)
            for x in ranks:
                value = c*prod(x-j for j in others) % modulus
                assert value == ((1 << guard) if x == i else 0)
            checked += 1
    return checked


def chance(count, density, retention):
    """Credit only the first four primes, in their actual candidate order."""
    d = arb(density)/10**15
    mass = (1-d)**count
    tail = arb(1)
    keep = arb(retention)/PPB
    result = arb(0)
    for j in range(4):
        tail -= mass
        result += tail*keep*(1-keep)**j
        mass *= (count-j)*d/((j+1)*(1-d))
    return result


def budget(rule, rate, count, cap, density, seconds):
    assert count <= SIEVE["survivors"] < 1 << 24
    false, first, second, fourth = walk(rule, COMPOSITE, True)
    retained = walk(rule, rate-1, False)[0]
    keep = retained*PPB//SCALE
    error = Fraction(count*false, SCALE)
    assert error < Fraction(1, 1 << 110)
    mean = Fraction(first, SCALE)
    m2 = Fraction(second, SCALE)
    m4 = Fraction(fourth, SCALE)
    margin = cap-4*rule.rounds-count*mean
    assert margin > 0
    overrun = (2*count*m4+3*(count*m2)**2)/margin**4
    hit = chance(count, density, keep)
    risk = error+overrun
    success = hit-arb(risk.numerator)/risk.denominator
    assert success > arb("0.502")
    return dict(rule=rule._asdict(), prime_min_ppb=rate, candidates=count,
                prime_keep_ppb_floor=keep, any_false_pass_log2_ceiling=-110,
                composite_mean_micropairs_ceiling=ceil(mean*10**6),
                composite_second_moment_ceiling=ceil(m2),
                composite_fourth_moment_ceiling=ceil(m4),
                pair_cap=cap, overrun_ppb_ceiling=ceil(overrun*PPB),
                modeled_retained_hit_ppb_floor=lower_bound(hit, PPB),
                modeled_success_ppb_floor=lower_bound(success, PPB),
                microseconds_per_pair_floor=seconds*10**6//cap)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record only for the initial calculation")
    ctx.prec = 192
    start = perf_counter()
    base = json.loads((HERE/"stream_signs.json").read_bytes())["result"]["model"]
    density = model()["density_per_quadrillion_lower"]
    seconds = YEAR-2*base["seconds_per_proof_slot"]
    assert seconds == base["screening_seconds"]
    assert SIEVE["trial_limit"] == 1 << 27 and M == 332192808
    # The two factor contributions are < 1/384 and < 2^-160.
    ceiling = Fraction(2, 3)+Fraction(1, 384)+Fraction(1, 1 << 160)
    assert ceiling+Fraction(1, 1 << 159) < Fraction(COMPOSITE, PPB)
    assert M+30 > 2*(160+20) and PPB < 1 << 159
    result = dict(walk_checks=walk_controls(), seed_checks=seed_controls(),
                  composite_max_ppb=COMPOSITE, density_per_quadrillion_floor=density,
                  seconds_per_proof_slot=base["seconds_per_proof_slot"],
                  screening_seconds=seconds, fresh_seed_bytes_per_round=M+31+160+69,
                  strong=budget(Rule(1, 5, 0, 280, 1024), 950_000_000,
                                6_900_000, 24_300_000, density, seconds),
                  weak=budget(Rule(4, 11, -9, 2300, 8192), 791_600_000,
                              12_000_000, 158_800_000, density, seconds))
    elapsed = perf_counter()-start
    path = HERE/"shift_budget.json"
    if sys.argv[1:]:
        with path.open("x") as out:
            json.dump(dict(result=result, seconds=elapsed), out, indent=2)
            out.write("\n")
    assert json.loads(path.read_bytes())["result"] == result
    print(result, elapsed)


if __name__ == "__main__":
    main()
