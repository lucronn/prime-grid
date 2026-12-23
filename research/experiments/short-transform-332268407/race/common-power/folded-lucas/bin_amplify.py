"""Fixed-point amplification of the answer flag in the 65,536-bin model."""

from fractions import Fraction
import json
from math import ceil, comb
import sys

from flint import acb, arb, ctx

from bin_budget import MAX_PRIMES, first_two
from shift_budget import HERE, PPB, SCALE, Rule, lower_bound, walk


LENGTH = 21
STEPS = (LENGTH - 1) // 2


def chebyshev(x):
    previous, current = arb(1), x
    for _ in range(1, LENGTH):
        previous, current = current, 2 * x * current - previous
    return current


def phase_checks(normalizer):
    # exp(-2 i arccot(v)) = (v-i)/(v+i). The good and starting
    # directions receive the same phases in opposite order.
    phases = []
    for j in range(1, STEPS + 1):
        v = (2 * arb.pi() * j / LENGTH).tan() / 10
        phases.append(acb(v, -1) / acb(v, 1))
    rates = {Fraction(i, 128) for i in range(129)}
    rates.update(Fraction(i, 10000) for i in range(101))
    rates.update((Fraction(1, 65536), Fraction(1, 1 << 64)))
    tolerance = arb(2)**-115
    for q in rates:
        good = (arb(q.numerator) / q.denominator).sqrt()
        bad = (arb(q.denominator - q.numerator) / q.denominator).sqrt()
        x, y = acb(good), acb(bad)
        for source, target in zip(phases, reversed(phases)):
            x *= target
            change = (source - 1) * (good * x + bad * y)
            x += good * change
            y += bad * change
        expected = 1 - (chebyshev(bad * 10 / arb(99).sqrt()) / normalizer)**2
        assert abs(abs(x)**2 + abs(y)**2 - 1) < tolerance
        assert abs(abs(x)**2 - expected) < tolerance
    return len(rates)


def cached_draws():
    """What if a GPU precomputes the predictions for a small address register?"""
    answer = Fraction(1, 100)
    precision = Fraction(19, 20)
    target = Fraction(895439153, PPB)

    def threshold(hit_rate, credit):
        miss = Fraction(1)
        draws = 0
        while credit * (1 - miss) < target:
            draws += 1
            miss *= 1 - hit_rate
        return draws

    assert 1 - (1 - answer)**21 < Fraction(19028, 100000)
    assert 1 - (1 - answer * precision)**64 < Fraction(45715, 100000)
    assert threshold(answer * precision, 1) == 237
    assert threshold(answer, precision) == 285


def run():
    ctx.prec = 224
    cached_draws()
    base = json.loads((HERE / "bin_budget.json").read_bytes())
    classical, = [row for row in base["schedules"] if row["bins"] == 65536
                  and row["coverage_percent"] == 1 and row["conditional_precision_percent"] == 95]
    normalizer = chebyshev(10 / arb(99).sqrt())
    minimum = 1 - 1 / normalizer**2
    eta = Fraction(1, 65536) + Fraction(1, 1 << 43)
    ceiling = (1 + LENGTH**2 * eta) / 2
    assert 95 * minimum > arb("89.5") and ceiling < Fraction(504, 1000)
    checks = phase_checks(normalizer)

    count, cap = classical["candidates"], 19_600_000
    assert count == 7_100_000
    rule = Rule(1, 2, 0, 224, 512)
    false, mean, second, _ = walk(rule, 504_000_000, True)
    keep = walk(rule, 895_000_000, False)[0] * PPB // SCALE
    margin = cap - MAX_PRIMES * rule.rounds - Fraction(count * mean, SCALE)
    assert margin > 0
    overrun = Fraction(count * second, SCALE) / margin**2
    density = base["density_per_quadrillion_floor"]
    tail = comb(count, MAX_PRIMES + 1) * Fraction(density + 1, 10**15)**(MAX_PRIMES + 1)
    false_risk = Fraction(count * false, SCALE)
    assert false_risk < Fraction(1, 1 << 125)
    risk = overrun + tail + false_risk
    success = first_two(count, density, keep) - arb(risk.numerator) / risk.denominator
    assert success > arb("0.5342")
    uses = cap * LENGTH
    return dict(rotation_checks=checks, error_below_power_of_two=-115,
                min_amplified_answer_ppb=lower_bound(minimum, PPB),
                prime_pass_ppb_floor=lower_bound(minimum * 95 / 100, PPB),
                composite_pass_ppb_ceiling=ceil(ceiling * PPB), rule=rule._asdict(),
                count=count, keep_ppb_floor=keep, overrun_ppb_ceiling=ceil(overrun * PPB),
                success_ppb_floor=lower_bound(success, PPB), trial_cap=cap,
                forward_per_trial=STEPS + 1, inverse_per_trial=STEPS, sampler_use_cap=uses,
                microseconds_per_use=base["campaign_screen_seconds"] * 10**6 // uses,
                classical_draw_cap=classical["draw_cap"],
                classical_shared_squares=classical["shared_seeds_and_squares"],
                classical_microseconds_per_draw=classical["microseconds_per_draw_floor"])


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record for the first run only")
    result = run()
    path = HERE / "bin_amplify.json"
    if sys.argv[1:]:
        with path.open("x") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    assert json.loads(path.read_bytes()) == result
    print(json.dumps(result, indent=2))
