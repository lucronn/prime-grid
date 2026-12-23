"""Certify random-progression spectral bounds and price complete trials."""
from fractions import Fraction
import json
from math import comb
from pathlib import Path
import sys

from flint import arb, ctx

from bin_budget import MAX_PRIMES, SHARED_SECONDS, first_two
from root_budget import HERE, PPB, ceiling, lower_bound, noisy_walk


# Coefficient lower bound in thousandths, samples per row, number of rows,
# maximum error in multiples of 1/J, threshold amplitude as a percent of c0.
ROWS = (
    (400, 512, 3, 8, 70),
    (300, 1024, 3, 12, 72),
    (250, 1024, 4, 12, 61),
    (200, 2048, 4, 16, 69),
    (125, 4096, 4, 24, 69),
)


def spectral_bound(strength, length, copies, distance, amplitude):
    c = arb(strength)/1000
    size = 3*length
    assert distance*8 <= length and copies >= 2
    assert 8*(arb.pi()/8).sin() > 3
    threshold = (c*amplitude/100)**2
    signal_square = (3*c/arb.pi())**2
    error = (1-c*c)/length
    correct = (1-error/(signal_square-threshold))**copies
    assert 0 < threshold < signal_square-error
    # Sidelobe bound is affine in the actual squared coefficient.
    m = Fraction(strength, 1000)**2
    offset = max((1-2*m)/length + 2*m/(9*distance**2), Fraction(1, 9*distance**2))
    r = arb(offset.numerator)/offset.denominator/threshold
    assert 0 < r < 1
    fourth = c**4/1000
    deviations = size*(length-1)*length*(2*length-1)/(3*arb(length)**4)*fourth
    coefficient = (1-r**copies-copies*r**(copies-1)*(1-r))/(1-r)**2
    false = size*r**copies + coefficient*deviations/threshold**2
    passed = correct-false
    assert passed > arb("0.8")
    return dict(coefficient_per_thousand=strength, length=length, rows=copies,
                distance=distance, threshold_percent=amplitude,
                correct_score_ppb_floor=lower_bound(correct, PPB),
                far_score_ppb_ceiling=ceiling(false*PPB),
                prime_pass_ppb_floor=lower_bound(passed, PPB))


def campaign(accuracy, tolerance, labels, offsets, barrier=1):
    """Use a shared seed per offset and another for the slope in each round."""
    base = json.loads((HERE/"screen_band.json").read_bytes())
    assert base["screening_seconds"] == 27_023_977
    composite = Fraction(1, 2) + 4*tolerance-8*tolerance**2 + Fraction(1, 10**8)
    p = arb(composite.numerator)/composite.denominator
    rounds = 2048
    mean, second, keep = noisy_walk(p, accuracy, arb(barrier)/100, rounds)
    retention = lower_bound(keep, PPB)
    density = base["density_per_quadrillion_floor"]
    # Increment positions by ten thousand and reserve a 0.2% overrun risk.
    count = 4_300_000
    while first_two(count, density, retention) < arb("0.504"):
        count += 10_000
        assert count <= base["available_positions"]
    tv = arb((offsets+1)*rounds)/2**160
    variance = count*second+2*count**2*rounds**2*tv
    cap = ceiling(count*mean+(500*variance).sqrt())+MAX_PRIMES*rounds
    margin = cap-MAX_PRIMES*rounds-count*mean
    overrun = variance/margin**2
    false = count*((-arb(100)).exp()+tv)
    assert false < arb(2)**-110
    tail = comb(count, MAX_PRIMES+1)*(arb(density+1)/10**15)**(MAX_PRIMES+1)
    success = first_two(count, density, retention)-tv-false-overrun-tail
    assert success > arb("0.5")
    shared = (2*offsets+1)*SHARED_SECONDS*rounds
    budget = base["screening_seconds"]-shared
    assert budget > 0
    return dict(prime_percent=accuracy, composite_ppb_ceiling=ceiling(p*PPB),
                labels=labels, offsets=offsets, tolerance=str(tolerance),
                barrier_hundredths=barrier, rounds=rounds, positions=count,
                retained_ppb_floor=retention, overrun_ppb_ceiling=ceiling(overrun*PPB),
                success_ppb_floor=lower_bound(success, PPB), shared_seconds=shared,
                trials=cap, trial_microseconds=budget*10**6//cap,
                nanoseconds_per_label=budget*10**9//(labels*cap))


def run():
    ctx.prec = 224
    proven = []
    for row in ROWS:
        bound = spectral_bound(*row)
        _, length, copies, distance, _ = row
        rate = bound["prime_pass_ppb_floor"]//10**7
        plan = campaign(rate, Fraction(distance, length), length*copies, copies)
        proven.append(dict(hypothesis=bound, plan=plan))
    # Standalone targets for any successful decoder, including the single-row test.
    goals = [campaign(rate, Fraction(1, 64), length, 0, barrier)
             for length, rate, barrier in ((64, 85, 25), (128, 85, 25), (256, 90, 1),
                                           (512, 75, 50), (1024, 95, 1))]
    codes = json.loads((HERE/"root_word.json").read_bytes())["bounds"]
    code_plans = []
    for length, accuracy, barrier in ((256, 65, 15), (320, 65, 1), (512, 60, 35), (640, 60, 15)):
        row = next(v for v in codes if (v["calls"], v["accuracy"]) == (length, accuracy))
        rate = row["prime_floor_ppb"]//10**7
        plan = campaign(rate, Fraction(row["tolerance"]), length, 0, barrier)
        assert plan["composite_ppb_ceiling"] == row["composite_ceiling_ppb"]
        code_plans.append(dict(input_accuracy=accuracy, plan=plan))
    return dict(spectral=proven, direct_targets=goals, sign_word=code_plans)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record on first run only")
    result = run()
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:]:
        with path.open("x") as out:
            json.dump(result, out, indent=2)
            out.write("\n")
    assert result == json.loads(path.read_bytes())
    for item in result["spectral"]:
        print(item["hypothesis"], item["plan"]["nanoseconds_per_label"])
    for plan in result["direct_targets"]:
        print(plan["labels"], plan["prime_percent"], plan["trial_microseconds"],
              plan["nanoseconds_per_label"])
