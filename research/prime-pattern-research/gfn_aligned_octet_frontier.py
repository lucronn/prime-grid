"""Bound the fractional screening frontier using integer primary quotas."""

from contextlib import redirect_stdout
from decimal import Decimal as D, ROUND_CEILING, localcontext
from functools import cache
from math import exp, expm1, factorial, log, log2

import numpy as np

from gfn_aligned_octet_price import (EARLY, INFLATION, LIVE, PLAIN, PRICES, RECOVERY,
                                     TARGETS, V_RATES, V_TOTALS, YEAR, carry,
                                     proof_tariff, schedule)


OFFSET = log2(1.25)
FIRST, LAST = 79 + OFFSET, 83 + OFFSET
FEE = D(".278581776") * D("1.25")
DEBIT = RECOVERY.RESIDUAL + D("1e-5") + D("1e-10")
PROBABILITY = RECOVERY.models.prime_rate(D(1)) / 79
QUOTAS = np.arange(1_560_000, 1_670_001)
FORMS = (("ordinary", 8_838_021_632, 0), ("alternating", 8_033_501_696, 0),
         ("surcharge", 8_033_501_696, 10_092_544))
LAYOUTS = (("forward", 641, 643), ("local", 650, 652))


def check_ranges():
    for j, u in enumerate((9448, 9566, 9692, 9834, 9949), 79):
        fraction = exp(-1024 / 1023 * 52 * u / 524288)
        required = .90 * 32 / (max(79, j - 1) + OFFSET)
        assert fraction > required
    best = float(PROBABILITY) * LAST
    assert -expm1(QUOTAS[0] * np.log1p(-best)) < float(D(".5") + DEBIT)
    assert QUOTAS[-1] * best < 1
    assert QUOTAS[-1] < .90 * 32 * LIVE / LAST


def retry_counts():
    """Solve the original Bernstein inequality at its positive root."""
    pool = RECOVERY.pool
    z = -log(float(pool.RISK))
    p = -expm1(-float(pool.ONE))
    c = 7 * RECOVERY.grid.SLOTS - 1
    linear = z * (p + 1 / 3)
    delta = linear + np.sqrt(linear**2 + 2 * z * p * (318 * QUOTAS + c))
    root = (delta + 318 * QUOTAS * p + c) / (1 - p)
    assert np.abs(root - np.rint(root)).min() > 1e-8
    return np.ceil(root).astype(np.int64) + RECOVERY.MASS.adjustment + 5000


def overflow_floor(trials, probability):
    """Lower bound the pressure calculation's eight explicit binomial terms."""
    k = RECOVERY.MASS.pairs + 1
    mass = ((trials - k + 1) * probability)**k / float(factorial(k))
    mass *= np.exp(-(trials - k) * probability / (1 - probability))
    total = mass.copy()
    for i in range(k, k + 7):
        mass *= probability / (1 - probability) * (trials - i) / (i + 1)
        total += mass
    return total


def relaxed_depth(density, retries):
    """Necessary depth using only one fault law, without its retry tails."""
    rate = float(density * PROBABILITY)
    target = float(TARGETS[density][0] + DEBIT)
    # A feasible gross score must already reach target at full fill.
    log_failure = np.log1p(-target) / QUOTAS
    first_bits = -np.expm1(log_failure) / rate
    mean = .90 * 32 * LIVE / first_bits
    fill = 1 - LIVE / (16 * QUOTAS * (mean - QUOTAS))
    assert np.all((0 < fill) & (fill < 1))

    intensity = float(RECOVERY.pool.ONE * INFLATION)
    p = -expm1(-intensity)
    q = intensity**3 / 6
    initial = 318 * q * sum(p**i for i in range(8))
    loss = np.zeros_like(first_bits)
    previous = np.full_like(first_bits, target)
    gaps = RECOVERY.MASS.gaps
    for gap, following in zip(gaps, (*gaps[1:], None), strict=True):
        intervals = 318 * (QUOTAS - gap)
        tail = overflow_floor(intervals + retries, q)
        pressure = initial + intervals * p**8 + tail
        assert np.max(pressure) < 1
        step = 0 if following is None else -np.expm1((QUOTAS - following) * log_failure)
        loss += pressure * (previous - step)
        previous = step
    threshold = -np.expm1(np.log1p(-target / fill - loss) / QUOTAS) / rate
    return np.maximum(FIRST, threshold - 1e-9)


@cache
def witness(jobs, density, lower):
    """Round a feasible depth to whole batches and replay the full Decimal score."""
    starts = RECOVERY.capacities(jobs, RECOVERY.MASS)[0] + 5000
    target = TARGETS[density][0]
    depth = D(str(lower))
    for _ in range(5):
        batches = int((D(2)**(depth - 44)).to_integral_value(rounding=ROUND_CEILING))
        bits = D(44) + D(batches).ln() / D(2).ln()
        mean = D(".90") * 32 * LIVE / bits
        fill = 1 - D(LIVE) / (16 * jobs * (mean - jobs))
        p = PROBABILITY * density * bits
        gross = fill * (1 - (1 - p)**jobs)
        delivered, _ = RECOVERY.delivery(jobs, p, fill, gross, RECOVERY.MASS,
                                          (starts, starts), INFLATION)
        score = delivered - DEBIT
        if score >= target:
            assert FIRST <= float(bits) <= LAST
            screen = EARLY + (batches - (1 << 26)) * FEE / YEAR
            return starts, bits, score, screen
        derivative = fill * jobs * (1 - p)**(jobs - 1) * PROBABILITY * density
        depth = bits + (target - score) / derivative + D("1e-9")
    raise ArithmeticError("fractional witness did not reach the score")


def rates(base, extra, plain, mixed):
    def scale(original, revised):
        lanes = 8257 * 256
        return D(base + (revised - 770) * lanes + extra) / (base + (original - 770) * lanes)

    return scale(721, mixed), scale(720, plain)


def compare(density, bill, mixed, anchors, retries, depths, label, rates, old, fixed_early=False):
    phase, plain = rates
    unit = (bill.overhead + (mixed * phase + PLAIN * plain) / 1000) / YEAR
    retry = (bill.retry + D("1.05") * carry.SPAN * max(phase, plain) / 1000) / YEAR
    early = EARLY if fixed_early else D(0)
    available = old - (bill.fixed + 3 * 86400) / YEAR - early
    surplus = float(available) - QUOTAS * float(unit) - retries * float(retry)
    screen = float(EARLY - early) + (np.exp2(depths - 44) - (1 << 26)) * float(FEE / YEAR)
    cap = np.where(depths <= LAST, surplus / screen, -np.inf)
    i = int(cap.argmax())
    jobs = int(QUOTAS[i])
    starts, bits, score, actual = witness(jobs, density, float(depths[i]))
    assert starts == retries[i]
    feasible = (available - unit * jobs - retry * starts) / (actual - early)
    upper = float(cap[i]) + 1e-9
    endpoints = max((available - unit * row.jobs - retry * row.retries) / (row.screen - early)
                    for row in anchors)
    assert 0 < endpoints <= feasible <= upper < float(feasible) + .0001
    print("late" if fixed_early else "all", label, density,
          f"{float(endpoints):.7f}", f"{float(feasible):.8f}",
          f"{upper:.8f}", f"{float(bits):.7f}", jobs, starts, round(score, 13))


def study():
    check_ranges()
    retries = retry_counts()
    with redirect_stdout(None):
        bill, mixed = proof_tariff()
    for density, (_, earlier, slower) in TARGETS.items():
        with redirect_stdout(None):
            anchors = [schedule(j, density, LIVE) for j in range(79, 84)]
        assert max(row.jobs for row in anchors) < QUOTAS[-1]
        depths = relaxed_depth(density, retries)
        for row in anchors:
            i = row.jobs - QUOTAS[0]
            assert row.retries == retries[i] and depths[i] <= row.band + OFFSET
        controls = [(*PRICES[0], earlier), (*PRICES[1], slower), (*V_RATES, V_TOTALS[density]),
                    ("V/earlier", *V_RATES[1:], earlier)]
        for form, base, extra in FORMS:
            for layout, plain, carry_mixed in LAYOUTS:
                fm, fp = rates(base, extra, plain, carry_mixed)
                print(form, layout, "mixed/plain reduction %", round(100 * (1 - fm), 7),
                      round(100 * (1 - fp), 7))
                for name, m, p, old in controls:
                    compare(density, bill, mixed, anchors, retries, depths, name,
                            (fm * m, fp * p), old)
                    if form == "alternating" and layout == "forward":
                        compare(density, bill, mixed, anchors, retries, depths, name,
                                (fm * m, fp * p), old, fixed_early=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable screening and quota controls")
    with localcontext() as context:
        context.prec = 60
        study()
