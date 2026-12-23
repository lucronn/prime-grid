"""Conditional budgets for a one-square predictor that can abstain."""

from fractions import Fraction
from functools import cache
from itertools import product
import json
from math import ceil, comb, prod
import sys

from flint import arb, ctx

from shift_budget import HERE, M, PPB, SCALE, SIEVE, Rule, lower_bound, walk


WIDTH = M + 31
SEED_BITS = 2 * WIDTH + 160
SHARED_SECONDS = 10
MAX_PRIMES = 16
GRID = 128
UP = 1 << 80

# Within each (bins, precision %) group the rows use 1, 2, 5, 10, 20% coverage.
# Entries are block length, loss, advance score, round limit, ranks, draw cap / block length.
PLANS = {
    (256, 95): [
        (198, 2, 544, 1600, 10_750_000, 29_550_000),
        (112, 2, 296, 768, 8_400_000, 12_250_000),
        (47, 2, 240, 576, 7_700_000, 8_950_000),
        (24, 2, 224, 512, 7_300_000, 8_050_000),
        (12, 2, 216, 480, 6_900_000, 7_500_000),
    ],
    (65536, 95): [
        (258, 2, 216, 480, 7_100_000, 7_450_000),
        (125, 2, 216, 512, 7_300_000, 7_650_000),
        (49, 2, 216, 512, 7_350_000, 7_700_000),
        (24, 2, 216, 512, 7_300_000, 7_650_000),
        (12, 2, 216, 480, 6_900_000, 7_300_000),
    ],
    (256, 100): [
        (217, 3, 312, 864, 8_500_000, 17_000_000),
        (102, 2, 288, 640, 7_350_000, 10_300_000),
        (47, 2, 240, 448, 6_100_000, 7_100_000),
        (22, 2, 224, 448, 6_350_000, 7_000_000),
        (11, 2, 216, 384, 6_000_000, 6_550_000),
    ],
    (65536, 100): [
        (246, 2, 216, 384, 5_950_000, 6_250_000),
        (119, 2, 216, 416, 6_100_000, 6_400_000),
        (47, 2, 216, 416, 6_100_000, 6_400_000),
        (22, 2, 216, 416, 6_350_000, 6_700_000),
        (11, 2, 216, 384, 6_000_000, 6_350_000),
    ],
}


def cells(bins, block):
    """Round D(z) and the block success probability up on every interval."""
    eta = UP // bins + (UP >> 43)
    denominator = GRID * block
    unit = denominator**block
    assert block > 8
    for i in range(8 * GRID + 1):
        # z is the per-draw abstention probability. The last cell goes to zero.
        high = denominator - i
        low = high - 1 if i < 8 * GRID else 0
        duration = block * UP
        if i:
            numerator = UP * denominator * (unit - high**block)
            duration = -(-numerator // (i * unit))
        unanswered_lower = (UP * low**block) // unit
        bias_upper = (eta * duration + UP - 1) // UP
        rate = (UP - unanswered_lower + bias_upper + 1) // 2
        yield duration, rate


@cache
def composite_bounds(bins, block, loss):
    """Certify the raw mean in units of block/1000 and the pass rate in ppb."""
    bounds = list(cells(bins, block))
    max_rate = max(rate for _, rate in bounds)
    assert max_rate * (loss + 1) < UP * loss

    def valid(limit):
        # x = 1 - D/(block * limit/1000) must upper-bound the first ascent.
        den = UP * block * limit
        full = den**(loss + 1)
        for duration, rate in bounds:
            num = den - 1000 * duration
            if num <= 0:
                return False
            if rate * full + (UP - rate) * num**(loss + 1) > UP * num * den**loss:
                return False
        return True

    low, high = 999, 4000
    assert valid(high)
    while high - low > 1:
        mid = (low + high) // 2
        if valid(mid):
            high = mid
        else:
            low = mid
    return (max_rate * PPB + UP - 1) // UP, Fraction(high, 1000)


def first_two(count, density, keep):
    d = arb(density) / 10**15
    none = (1 - d)**count
    one = count * d * none / (1 - d)
    r = arb(keep) / PPB
    return r * (1 - none) + r * (1 - r) * (1 - none - one)


def evaluate(base, bins, precision, coverage, plan):
    block, loss, accept, rounds, count, cap = plan
    assert count <= base["available_positions"]
    rule = Rule(1, loss, 0, accept, rounds)
    p0, mean = composite_bounds(bins, block, loss)
    p1 = Fraction(precision, 100) * (1 - Fraction(100 - coverage, 100)**block)
    lower_rate = int(p1 * PPB)
    assert lower_rate > p0
    false, _, second, _ = walk(rule, p0, True)
    keep = walk(rule, lower_rate, False)[0] * PPB // SCALE

    # One stream of independent seeds shared by all live candidates. The
    # approximation is for a pair of whole tapes, including unused suffixes.
    seeds = block * rounds
    tv = Fraction(seeds, 1 << 160)
    false_risk = count * (Fraction(false, SCALE) + tv)
    assert false_risk < Fraction(1, 1 << 110)
    margin = cap - MAX_PRIMES * rounds - count * mean
    assert margin > 0
    variance = Fraction(count * second, SCALE) + 2 * count**2 * rounds**2 * tv
    overrun = variance / margin**2
    density = base["density_per_quadrillion_floor"]
    initial = first_two(count, density, keep)
    high = Fraction(density + 1, 10**15)
    tail = comb(count, MAX_PRIMES + 1) * high**(MAX_PRIMES + 1)
    risk = false_risk + overrun + tail + tv
    success = initial - arb(risk.numerator) / risk.denominator
    assert success > arb("0.502")
    seconds = base["screening_seconds"] - seeds * SHARED_SECONDS
    draw_cap = block * cap
    assert seconds > 0
    return dict(bins=bins, coverage_percent=coverage, conditional_precision_percent=precision,
                block_length=block, rule=rule._asdict(), candidates=count,
                composite_pass_ppb_ceiling=p0, prime_pass_ppb_floor=lower_rate,
                prime_keep_ppb_floor=keep, composite_mean_millidraws_ceiling=int(1000 * block * mean),
                composite_second_moment_draws_ceiling=ceil(Fraction(second * block**2, SCALE)),
                any_false_pass_log2_ceiling=-110, more_than_16_primes_ppb_ceiling=ceil(tail * PPB),
                overrun_ppb_ceiling=ceil(overrun * PPB),
                retained_hit_ppb_floor=lower_bound(initial, PPB),
                campaign_success_ppb_floor=lower_bound(success, PPB),
                shared_seeds_and_squares=seeds, shared_seconds=seeds * SHARED_SECONDS,
                draw_cap=draw_cap, microseconds_per_draw_floor=seconds * 10**6 // draw_cap)


def small_controls():
    """Enumerate raw ternary outcomes, independently of the block walk."""
    checks = 0
    for weights in ((1, 1, 2), (2, 1, 2)):
        total = sum(weights)
        rate = Fraction(weights[0] * (total + weights[2]), total**2)
        for loss in (2, 3):
            rule = Rule(1, loss, 0, 4, 4)
            win = first = second = 0
            for tape in product(range(3), repeat=8):
                weight = prod(weights[i] for i in tape)
                score = waiting = completed = 0
                for draws, outcome in enumerate(tape, 1):
                    waiting += 1
                    if outcome == 2 and waiting < 2:
                        continue
                    waiting = 0
                    completed += 1
                    score += 1 if outcome == 0 else -loss
                    if score >= rule.accept:
                        win += weight
                        break
                    if score <= 0 or completed == rule.rounds:
                        break
                first += weight * draws
                second += weight * draws**2
                checks += 1
            valid = Fraction(win, total**8)
            lower = walk(rule, int(rate * PPB), False)
            upper = walk(rule, ceil(rate * PPB), True)
            assert lower[0] <= valid * SCALE <= upper[0]
            assert first * SCALE <= 2 * upper[1] * total**8
            assert second * SCALE <= 4 * upper[2] * total**8
    return checks


def run():
    ctx.prec = 192
    base = json.loads((HERE / "screen_band.json").read_bytes())
    assert base["available_positions"] == 10_874_643
    assert base["screening_seconds"] == 27_023_977
    assert WIDTH == 332192839 and M % 2 == 0
    assert SIEVE["stride"] * (SIEVE["count"] - 1) < 1 << 30
    density = base["density_per_quadrillion_floor"]
    scale = arb.const_euler().exp() * 30 * 10**15
    assert density < scale / WIDTH and scale / (WIDTH - 1) < density + 1
    schedules = [evaluate(base, bins, precision, coverage, row)
                 for (bins, precision), plans in PLANS.items()
                 for coverage, row in zip((1, 2, 5, 10, 20), plans, strict=True)]
    return dict(raw_tape_controls=small_controls(), seed_bits=SEED_BITS,
                shared_seconds_per_seed_and_square=SHARED_SECONDS,
                campaign_screen_seconds=base["screening_seconds"],
                density_per_quadrillion_floor=density, schedules=schedules)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions and use --record only for the first calculation")
    result = run()
    path = HERE / "bin_budget.json"
    if sys.argv[1:]:
        with path.open("x") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    assert result == json.loads(path.read_bytes())
    print(result["raw_tape_controls"], "raw tape checks")
    for row in result["schedules"]:
        print(row["bins"], row["conditional_precision_percent"], row["coverage_percent"],
              row["campaign_success_ppb_floor"], row["microseconds_per_draw_floor"])
