"""Conditional screening prices for sequential observations on a Proth candidate."""
from functools import cache
from itertools import product
import json
from math import isqrt
from pathlib import Path

from flint import arb, ctx

from proth_rough import COUNT, leading
from twist_all import bias_bound


HERE = Path(__file__).resolve().parent
SCALE = 1 << 140
PPB = 10**9
BETA = 1 << 32
# Accuracy, positive update, negative magnitude, cap.
PARAMS = (
    (60, 182, 223, 4096),
    (65, 262, 357, 2048),
    (75, 405, 693, 768),
    (90, 588, 1609, 320),
)
# A screened integer can reach each subsequent depth only once.
LIMITS = (5000, 36, 1)
PRIMES = 16
DENSITY = 160846800
ADVANCE = 28_000
FIRST_REJECT = 975
LATER_REJECT = 5800
# Per label including the first of each walk, charged in wall microseconds.
# Round the sample upward for each depth. Sustained costs are an assumption.
GENERATION = (19_000, 55_000, 195_000)


def upper(a, b):
    return (a+b-1)//b


def down(x, scale):
    return int((x*scale).lower().floor().unique_fmpz())


def stop(pos, step, gain, loss, two_sided, reject, advance):
    votes = max(pos, step-pos) if two_sided else pos
    score = votes*gain - (step-votes)*loss
    if score >= advance:
        return 1
    if score <= -reject:
        return -1
    return 0


def iid(percent, gain, loss, limit, two_sided, reject, advance=ADVANCE):
    """Fair law rounded up, model prime's one-sided keep rounded down."""
    live = {0: SCALE}
    accepted = first = second = 0
    offset = 99 if two_sided else 0
    for step in range(1, limit+1):
        # Every currently live path incurs another draw.
        mass = sum(live.values())
        first += mass
        second += (2*step-1)*mass
        later = {}
        for pos, weight in live.items():
            for k, prob in ((pos+1, percent), (pos, 100-percent)):
                amount = (weight*prob+offset)//100
                result = stop(k, step, gain, loss, two_sided, reject, advance)
                if result == 1:
                    accepted += amount
                if result == 0 and amount:
                    later[k] = later.get(k, 0)+amount
        live = later
        if not live:
            break
    return accepted, first, second


def check():
    for both in (False, True):
        rate = 50 if both else 65
        for length in range(5, 12):
            exact = [0, 0, 0]
            for word in product((0, 1), repeat=length):
                weight = rate**sum(word)*(100-rate)**(length-sum(word))
                pos = 0
                for t, hit in enumerate(word, 1):
                    pos += hit
                    outcome = stop(pos, t, 2, 3, both, 4, 7)
                    if outcome:
                        break
                exact[0] += (outcome == 1)*weight
                exact[1] += t*weight
                exact[2] += t*t*weight
            result = iid(rate, 2, 3, length, both, 4, 7)
            for truth, bound in zip(exact, result):
                gap = bound*100**length-truth*SCALE
                assert (gap if both else -gap) >= 0 and abs(gap) < 10**5*100**length


@cache
def estimates(percent, gain, loss, limit):
    # Replace the walk by independent observations with explicit prefix costs.
    if percent == 100:
        false, mean, second = SCALE >> (limit-1), 3*SCALE, 11*SCALE
        keep = SCALE
    else:
        false, _, _ = iid(50, gain, loss, limit, True, LATER_REJECT)
        _, mean, second = iid(50, gain, loss, limit, True, FIRST_REJECT)
        keep = iid(percent, gain, loss, limit, False, FIRST_REJECT)[0]
    # (1+2 delta)^limit <= 1+3 limit/BETA, similarly for (1+delta)^limit.
    assert 6*limit < BETA and bias_bound(128)*BETA < 1
    multiplier = BETA+3*limit
    later = SCALE if percent == 100 else iid(percent, gain, loss, limit, False, LATER_REJECT)[0]
    return (keep*PPB//SCALE-upper(3*limit*PPB, BETA),
            later*PPB//SCALE-upper(3*limit*PPB, BETA),
            upper(false*multiplier*10**15, BETA*SCALE),
            upper(mean*multiplier*10**6, BETA*SCALE),
            upper(second*multiplier, BETA*SCALE))


def campaign(params, positions):
    percent, gain, loss, limit = params
    keep, later, false, mean, second = estimates(*params)
    assert keep > 0 and false < 10_000
    rate = arb(DENSITY)/10**15
    prime_hit = 1-(1-rate*(arb(keep)/PPB)*(arb(later)/PPB)**2)**positions
    # The class count is dominated by a binomial at each threshold under the model.
    # Use rounded-up means for the FULL list. Independence across depths is unnecessary.
    risks = arb(0)
    for ceiling, mean_upper in zip(LIMITS, (3600, 9, 0.18)):
        if ceiling == 1:
            risks += arb(18)**2/20000
        else:
            ratio = arb(mean_upper)/(ceiling+1)
            risks += ((1-ratio).exp()*ratio)**(ceiling+1)
    mu = arb(13)/10
    risks += ((1-mu/17).exp()*mu/17)**17
    # Any stage erroneously advancing a covered composite is charged to failure.
    risks += arb(positions*3*false)/10**15
    # Variance of the sum for the covered first-stage composites only.
    margin = isqrt(1000*positions*second)+1
    risks += arb(1)/1000
    # Also charge every first-stage exception and every prime the full length.
    first = upper(positions*mean, 10**6)+margin+(LIMITS[0]+PRIMES)*limit
    # Bound all later costs by their full length for now.
    middle = (LIMITS[0]+PRIMES)*limit
    final = (LIMITS[1]+PRIMES)*limit
    proof = json.loads((HERE/"shift_budget.json").read_bytes())["result"]["seconds_per_proof_slot"]
    seconds = 365*86400-3*proof-1000
    generation = sum(a*b for a, b in zip(GENERATION, (first, middle, final)))
    remaining = seconds*10**6-generation
    return dict(accuracy=percent, gain=gain, loss=loss, length=limit,
                positions=positions, retention_ppb=[keep, later], false_per_quadrillion=false,
                mean_microcalls=mean, second_moment=second,
                calls=[first, middle, final], screening_seconds=seconds,
                microseconds_per_call=seconds*10**6//(first+middle+final),
                generation_seconds=upper(generation, 10**6),
                predictor_microseconds=remaining//(first+middle+final),
                campaign_ppb=down(prime_hit-risks, PPB))


def main():
    ctx.prec = 160
    check()
    expected_primes, exceptions = leading()
    assert expected_primes < 1.30
    assert COUNT >= 7_500_000
    for depth, cap in zip((1, 3, 7), (3600, 9, 0.18)):
        assert exceptions[depth-1]+0.001 < cap
    for params, total in zip(((100, 0, 0, 64), *PARAMS),
                             (4_700_000, 7_500_000, 7_200_000, 6_700_000, 6_200_000)):
        row = campaign(params, total)
        assert row["campaign_ppb"] > PPB//2 and row["predictor_microseconds"] > 0
        print(row)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    main()
