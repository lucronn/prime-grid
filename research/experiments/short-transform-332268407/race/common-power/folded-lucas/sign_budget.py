"""Conditional cost of a four-input hidden-sign trial with two outputs."""

from decimal import Decimal, localcontext
import json
from math import comb
import sys

from flint import arb, ctx

from bin_budget import MAX_PRIMES, SEED_BITS, SHARED_SECONDS, first_two
from bin_tolerance import PREFIX, UPPER, crossing_control, exits
from shift_budget import HERE, M, PPB, lower_bound
from twist_bias import conditional_bound


# Composite ceiling in %, reject barrier in hundredths (0 means first miss),
# round limit, number of positions and cap on complete trials.
PLANS = (
    (65, 0, 224, 4_400_000, 12_800_000),
    (65, 1, 600, 6_370_000, 20_750_000),
    (65, 0, 224, 7_100_000, 20_600_000),
    (65, 1, 600, 7_100_000, 23_100_000),
    (85, 0, 600, 4_400_000, 29_800_000),
    (90, 0, 900, 4_400_000, 44_700_000),
    (85, 21, 3_200, 8_960_000, 101_250_000),
    (90, 41, 9_900, 10_630_000, 332_500_000),
)


def check_rates():
    """Normalize two independent prime twists, then use one tag twist."""
    bias = max(conditional_bound(96), conditional_bound(128))
    unit_pass = (1 + ((1 + bias) / 2)**2 + bias) / 2
    assert 10_000 * unit_pass < 6251
    bad_inputs = 4 * ((M + 31) // 30)
    assert 100 * (unit_pass + (1 - unit_pass) * bad_inputs / 2**30) < 65


def first_miss(p, rounds):
    mean = 1 / (1 - p)
    second = (1 + p) * mean**2
    # Direct finite geometric sums, with the last trial charged on all passes.
    first_sum = sum(p**j for j in range(rounds))
    second_sum = sum((2 * j + 1) * p**j for j in range(rounds))
    assert first_sum < mean and second_sum < second
    return mean, second, p**rounds, PPB, arb(0)


def noisy(p, hundredths, rounds):
    target = arb(95) / 100
    barrier = arb(hundredths) / 100
    gain = (target / p).log()
    loss = ((1 - p) / (1 - target)).log()
    width = gain + loss
    drift = loss - p * width
    assert drift > 0 and rounds >= PREFIX
    crossing_control(float(p), float(target), float(barrier), exits(p, gain, loss, barrier, 12))
    mean_credit, risk_credit = exits(p, gain, loss, barrier, PREFIX)
    mean = (barrier + loss - mean_credit) / drift
    second = ((barrier + loss)**2 + p * (1 - p) * width**2 * mean) / drift**2

    # A timeout implies fewer than this fraction of passes on a full tape.
    a = (arb(UPPER) / rounds + loss) / width
    assert 0 < a < target
    divergence = a * (a / target).log() + (1 - a) * ((1 - a) / (1 - target)).log()
    timeout = (-rounds * divergence).exp()
    keep = lower_bound(1 - (-barrier).exp() * (1 - risk_credit) - timeout, PPB)
    assert 0 < keep < PPB
    return mean, second, (-arb(UPPER)).exp(), keep, timeout


def direct_control(rate, rounds):
    """Integer masses on the full 65% versus 95% walk, denominator 20**step."""
    with localcontext() as context:
        context.prec = 70
        gain = (Decimal(19) / 13).ln()
        loss = Decimal(7).ln()
        live = {0: 1}
        advanced = work = 0
        for step in range(1, rounds + 1):
            advanced *= 20
            work *= 20
            later = {}
            for hits, mass in live.items():
                for count, weight in ((hits, mass * (20 - rate)), (hits + 1, mass * rate)):
                    score = count * gain - (step - count) * loss
                    if score <= Decimal("-0.01"):
                        work += step * weight
                    elif score >= 100:
                        advanced += weight
                        work += rounds * weight
                    else:
                        later[count] = later.get(count, 0) + weight
            live = later
        scale = Decimal(20)**rounds
        return advanced / scale, (work + rounds * sum(live.values())) / scale


def budget(base, composite, hundredths, rounds, count, cap):
    assert count <= base["available_positions"]
    p = arb(composite) / 100
    if hundredths:
        mean, second, false, keep, timeout = noisy(p, hundredths, rounds)
    else:
        mean, second, false, keep, timeout = first_miss(p, rounds)
    # Union bound over zero residues on one ideal prime tape. Round the loss
    # up by one part per billion even for the noisy schedule.
    assert M > 512 and 4 * rounds * PPB < 1 << 512
    keep -= 1
    tv = arb(6 * rounds) / (1 << 160)
    any_false = count * (false + tv)
    assert any_false < arb(2)**-110
    margin = cap - count * mean - MAX_PRIMES * rounds
    assert margin > 0
    overrun = (count * second + 2 * count**2 * rounds**2 * tv) / margin**2
    density = base["density_per_quadrillion_floor"]
    high = arb(density + 1) / 10**15
    tail = comb(count, MAX_PRIMES + 1) * high**(MAX_PRIMES + 1)
    success = first_two(count, density, keep) - tail - overrun - any_false - tv
    assert success > arb("0.502")
    operations = 8 * rounds
    shared = SHARED_SECONDS * operations
    seconds = base["screening_seconds"] - shared
    assert seconds > 0
    return dict(composite_percent_ceiling=composite,
                prime_percent_before_zero_loss=95 if hundredths else 100,
                reject_hundredths=-hundredths if hundredths else None,
                rounds=rounds, positions=count, trial_cap=cap,
                composite_mean_millitrials_ceiling=-lower_bound(-mean, 1000),
                composite_second_moment_ceiling=-lower_bound(-second, 1),
                prime_timeout_ppb_ceiling=-lower_bound(-timeout, PPB),
                prime_retained_ppb_floor=keep, any_false_pass_log2_ceiling=-110,
                overrun_ppb_ceiling=-lower_bound(-overrun, PPB),
                campaign_success_ppb_floor=lower_bound(success, PPB),
                shared_seeds=4 * rounds, shared_operations=operations, shared_seconds=shared,
                microseconds_per_trial_floor=seconds * 10**6 // cap)


def provision(base, schedule, extra, proof):
    """Pay for arbitrary exceptional composites through their proof attempts."""
    seconds = base["screening_seconds"] - schedule["shared_seconds"] - extra * proof
    cap = schedule["trial_cap"] + extra * schedule["rounds"]
    assert seconds > 0
    return dict(positions=schedule["positions"], exceptions=extra, trial_cap=cap,
                microseconds_per_trial_floor=seconds * 10**6 // cap)


def run():
    ctx.prec = 224
    base = json.loads((HERE / "screen_band.json").read_bytes())
    assert SEED_BITS == 664385838 and MAX_PRIMES == 16 and SHARED_SECONDS == 10
    assert base["screening_seconds"] == 27023977
    assert base["density_per_quadrillion_floor"] == 160846852
    check_rates()
    density = arb.const_euler().exp() * 30 / arb(M + 30.5, 0.5)
    assert base["density_per_quadrillion_floor"] < density * 10**15 < 160846853
    proof = json.loads((HERE / "shift_budget.json").read_bytes())["result"]["seconds_per_proof_slot"]
    schedules = [budget(base, *plan) for plan in PLANS]
    primary = schedules[1]
    assert primary["reject_hundredths"] == -1 and UPPER == 100
    false, work = direct_control(13, primary["rounds"])
    retained, _ = direct_control(19, primary["rounds"])
    assert false < Decimal(-100).exp()
    assert work * 1000 < primary["composite_mean_millitrials_ceiling"]
    assert retained * PPB > primary["prime_retained_ppb_floor"]
    extra = [provision(base, row, count, proof) for row in schedules[:2] for count in (1, 3, 6)]
    return dict(noisy_accept=UPPER, exit_prefix=PREFIX, seed_bits=SEED_BITS,
                schedules=schedules, proof_slot_seconds=proof, provision_for_exceptions=extra)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record for the first run only")
    result = run()
    path = HERE / "sign_budget.json"
    if sys.argv[1:]:
        with path.open("x") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    assert json.loads(path.read_bytes()) == result
