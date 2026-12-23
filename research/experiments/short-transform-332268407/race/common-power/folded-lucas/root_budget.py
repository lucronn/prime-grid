"""Price one checked square root of a signed short prime at a time."""

from fractions import Fraction
from itertools import combinations
import json
from math import gcd
import sys

from flint import arb, ctx, fmpz

from bin_tolerance import PREFIX, UPPER, crossing_control, exits
from shift_budget import HERE, M, PPB, lower_bound
from twist_bias import N_BITS, conditional_bound


PERFECT_ROUNDS = 144
# Prime pass percentage, lower barrier in hundredths, maximum trials per number.
NOISY = ((99, 1, 272), (95, 1, 416), (75, 17, 1792), (60, 44, 11200))


def ceiling(x):
    return -lower_bound(-x, 1)


def controls():
    """Enumerate all unit twists and verify signed squareness independently."""
    rows = []
    for n in (7, 15, 23, 63, 175, 231, 255, 495):
        assert n % 8 == 7
        factors = fmpz(n).factor()
        squares = {x * x % n for x in range(n)}
        units = hits = 0
        for s in range(1, n):
            if gcd(s, n) != 1:
                continue
            units += 1
            d = s * int(fmpz(s).jacobi(n))
            local = all(pow(d, (int(p) - 1) // 2, int(p)) == 1 for p, _ in factors)
            assert local == (d % n in squares)
            hits += int(local)
        assert hits * 2**(len(factors) - 1) == units
        rows.append(dict(n=n, units=units, soluble=hits))
    return rows


def pair_controls():
    """Three high bits from affine words with three low guard bits."""
    checked = 0
    for i, j in combinations(range(8), 2):
        pairs = [0] * 64
        for a in range(64):
            for b in range(64):
                x = ((a + b * i) % 64) >> 3
                y = ((a + b * j) % 64) >> 3
                pairs[8 * x + y] += 1
        assert set(pairs) == {64}
        checked += 1
    return checked


def rates():
    assert N_BITS == M + 31 and M >= 64 and 2**31 < 2**64 - 2
    assert conditional_bound(128) < Fraction(1, 2**30)
    # Lower bound for the count of 128-bit primes before discarding divisors.
    primes = (1 << 128) // 180 - 90 * (1 << 64)
    assert primes > 2**120 > 4 * N_BITS
    assert Fraction(N_BITS, primes) < Fraction(1, 2**80)
    bias = arb(1) / 2**30
    return (1 + bias) / 2, arb(1) / 2 - bias, (1 + 9 * bias) / 4


def perfect_independent(base, density, p):
    rounds = PERFECT_ROUNDS
    miss = 1 - density
    rate = 1 - (1 - p) * density
    cap = rounds + ceiling((arb("0.5") / miss).log() / rate.log())
    assert cap - rounds + 1 <= base["available_positions"]
    false = cap * p**rounds
    success = 1 - miss * rate**(cap - rounds) - false
    assert false < arb(2)**-110 and success > arb("0.5")
    assert 1 - miss * rate**(cap - rounds - 1) < arb("0.5")
    return dict(rounds=rounds, trial_cap=cap, maximum_positions=cap - rounds + 1,
                campaign_success_per_trillion_floor=lower_bound(success, 10**12),
                microseconds_per_trial_floor=base["screening_seconds"] * 10**6 // cap)


def factor_profile(base, density, p, minimum, exceptions):
    """Price a separate hypothesis on the frequency of low factor counts."""
    proportion = arb(1) / 2**(minimum - 1)
    good = proportion + (1 - proportion) / 2**30
    z = 1 - density * (1 - good)
    lam = -z.log()
    ratio = (1 - p) * (z - good) / ((z - p) * (1 - good))
    assert good < p and ratio > 1
    log_extra = exceptions * ratio.log()
    risk = arb(1) / 100
    rounds = PERFECT_ROUNDS
    cap = rounds + ceiling((log_extra - (arb("0.5") - risk).log()) / lam)
    assert cap - rounds + 1 <= base["available_positions"]
    success = 1 - (log_extra - lam * (cap - rounds)).exp() - risk - cap * p**rounds
    assert success > arb("0.5")
    return dict(minimum_distinct_factors=minimum, fewer_factors_allowed=exceptions,
                assumed_profile_failure_percent_ceiling=1, trial_cap=cap,
                maximum_positions=cap - rounds + 1,
                campaign_success_per_trillion_floor=lower_bound(success, 10**12),
                microseconds_per_trial_floor=base["screening_seconds"] * 10**6 // cap)


def shared_perfect(base, density, p, low, joint):
    """Sum bounds over the possible locations of the first prime."""
    rounds = PERFECT_ROUNDS
    mean = 1 / (1 - p)
    mean_lower = (1 - low**rounds) / (1 - low)
    variance = (1 + p) * mean**2 - mean_lower**2
    covariance = (1 + p) * mean / (1 - joint) - mean_lower**2
    assert variance > 0 and covariance > 0

    def evaluate(count):
        k = count - 1
        v = k * variance + k * (k - 1) * covariance
        radius = v.sqrt() / mean
        weight = (1 - density)**k
        first = weight * (1 + arb.pi() * radius / 2)
        last = (1 - weight) * radius**2 * (1 + arb(k).log()) / k
        risk = (density + arb(1) / 10**15) * (first + last)
        success = 1 - (1 - density)**count - risk - count * p**rounds
        return success, risk

    left, right = 4_300_000, 4_400_000
    assert evaluate(left)[0] < arb("0.5") < evaluate(right)[0]
    while right - left > 1:
        middle = (left + right) // 2
        if evaluate(middle)[0] < arb("0.5"):
            left = middle
        else:
            right = middle
    success, risk = evaluate(right)
    cap = rounds + ceiling((right - 1) * mean)
    assert success > arb("0.5") and right <= base["available_positions"]
    assert right * p**rounds < arb(2)**-110
    seconds = base["screening_seconds"]
    return dict(rounds=rounds, positions=right, trial_cap=cap,
                workload_risk_ppb_ceiling=ceiling(risk * PPB),
                campaign_success_per_trillion_floor=lower_bound(success, 10**12),
                microseconds_per_trial_floor=seconds * 10**6 // cap)


def noisy_walk(p, percent, barrier, rounds):
    target = arb(percent) / 100
    gain = (target / p).log()
    loss = ((1 - p) / (1 - target)).log()
    width = gain + loss
    drift = loss - p * width
    length = min(1024 if percent <= 60 else PREFIX, rounds)
    assert drift > 0 and length >= 12
    crossing_control(float(p), float(target), float(barrier), exits(p, gain, loss, barrier, 12))
    work_credit, risk_credit = exits(p, gain, loss, barrier, length)
    mean = (barrier + loss - work_credit) / drift
    second = ((barrier + loss)**2 + p * (1 - p) * width**2 * mean) / drift**2
    cutoff = (arb(UPPER) / rounds + loss) / width
    assert 0 < cutoff < target
    kl = cutoff * (cutoff / target).log() + (1 - cutoff) * ((1 - cutoff) / (1 - target)).log()
    timeout = (-rounds * kl).exp()
    keep = 1 - (-barrier).exp() * (1 - risk_credit) - timeout
    assert 0 < keep < 1
    return mean, second, keep


def noisy_independent(base, density, p, percent, hundredths, rounds):
    mean, second, keep = noisy_walk(p, percent, arb(hundredths) / 100, rounds)
    # Shift the dominating composite charge to have *exact* mean 'mean'.
    second += mean**2
    limit = rounds + mean
    assert rounds > mean
    x = density * keep / mean
    growth = (x * limit).exp()
    penalty = growth * (x * second / 2 + density * (1 - keep) * rounds)
    lam = density * keep / (mean + penalty)
    assert 0 < lam < x and (1 - keep) * (lam * rounds).exp() < 1
    assert (1 - density) * (1 + lam * mean + lam**2 * growth * second / 2) + (
        density * (1 - keep) * (lam * rounds).exp()) < 1
    cap = rounds + ceiling(arb(2).log() / lam)
    count = base["available_positions"]
    margin = count * mean - (cap - rounds)
    assert margin > 0
    exhausted = (-margin**2 / (2 * count * second)).exp()
    false = count * (-arb(UPPER)).exp()
    assert false < arb(2)**-110
    success = 1 - (-lam * (cap - rounds)).exp() - exhausted - false
    assert success > arb("0.5")
    return dict(prime_percent=percent, reject_hundredths=-hundredths,
                rounds=rounds, trial_cap=cap, prime_keep_ppb_floor=lower_bound(keep, PPB),
                composite_mean_microtrials_ceiling=ceiling(mean * 10**6),
                cohort_exhaustion_ppb_ceiling=ceiling(exhausted * PPB),
                campaign_success_per_trillion_floor=lower_bound(success, 10**12),
                microseconds_per_trial_floor=base["screening_seconds"] * 10**6 // cap)


def run():
    ctx.prec = 224
    base = json.loads((HERE / "screen_band.json").read_bytes())
    assert base["screening_seconds"] == 27023977 and base["available_positions"] == 10874643
    density = arb(base["density_per_quadrillion_floor"]) / 10**15
    assert density < arb.const_euler().exp() * 30 / arb(M + 30.5, 0.5) < density + arb(1) / 10**15
    p, low, joint = rates()
    common = shared_perfect(base, density, p, low, joint)
    remaining = base["screening_seconds"] - 20 * PERFECT_ROUNDS
    common["microseconds_after_two_ten_second_setups_per_round"] = remaining * 10**6 // common["trial_cap"]
    profiles = ((3, 1000), (5, 100_000), (8, 100_000))
    return dict(controls=controls(), pair_controls=pair_controls(),
                perfect_independent=perfect_independent(base, density, p),
                perfect_pairwise=shared_perfect(base, density, p, low, p**2),
                perfect_common=common,
                noisy_accept=UPPER,
                noisy_independent=[noisy_independent(base, density, p, *row) for row in NOISY],
                extra_factor_hypotheses=[factor_profile(base, density, p, *row) for row in profiles])


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record for the first run only")
    result = run()
    path = HERE / "root_budget.json"
    if sys.argv[1:]:
        with path.open("x") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    assert json.loads(path.read_bytes()) == result
