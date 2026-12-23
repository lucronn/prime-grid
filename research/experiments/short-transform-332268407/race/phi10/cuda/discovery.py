"""Compare the T4 measurements with and without a proposed P-1 screen.

Costs start after trial factoring. The margin must cover any extra trial
factoring, GCDs, checks, recovery, and final order checks. All probability
estimates assume a hypothetical supply of comparable independent inputs.
"""
from hashlib import sha256
import json
from math import ceil, isclose, log, log1p
import sys

from assemble import HERE, PLAN, RACE, ROOT, require
from verify import evaluate, read

sys.path.insert(0, str(RACE / "quartets/odds"))
from sensitivity import B1S, DAY, L, RANKED, WORK, pm1_model, schedules


def projection(one_in, days):
    trials = ceil(log(0.5) / log1p(-1 / one_in))
    return dict(one_in=one_in, days=days, trials_50=trials, t4_years_50=trials * days / 365)


def compare(depths=(51, 56, 57, 58, 59, 60, 61, 62, 63, 67)):
    summary = evaluate()
    require(summary == read("summary.json"), "T4 summary changed")
    sample = summary["methods"][summary["fastest"]]
    target = summary["target"]
    reference = projection(target["reference_rough_one_in"], target["reference_ms"] / DAY)
    full_days = sample["arithmetic_days"]
    observed = json.loads((ROOT / "deeper.json").read_bytes())["result"]["deeper"]
    require(observed["hi"] == 51 and PLAN["rank"] in observed["remaining"], "different sieve")
    direct = projection(target["rough_one_in"], full_days)
    require(isclose(full_days / target["target_days"], sample["cost_ratio"]), "different break-even")
    model = RANKED / "pm1prob.c"
    expected = json.loads((RANKED / "effort-ranking.json").read_bytes())["pm1_source_sha256"]
    require(sha256(model.read_bytes()).hexdigest() == expected, "smoothness table changed")
    survive = pm1_model(model)
    plans = schedules(json.loads((WORK / "bounded-comparison.json").read_bytes()))
    # q = 10*m*k+1. Replacing 2*L in the old lcm exponent by 10*m
    # increases it by 5/4, so allow one extra bit for every plan.
    stride = 10 << 20
    require(4 * stride == 5 * (2 * L), "unexpected order ratio")
    square_days = sample["mixed_ms"] / DAY
    results = {}
    for bits in depths:
        first = {b: survive(stride // 2, bits, b, b) for b in B1S}
        both = {pair: survive(stride // 2, bits, *pair) for pair in plans}
        denominator = direct["one_in"] * observed["hi"] / bits
        budget = reference["days"] * reference["one_in"] / denominator

        def average(pair, hazard=1.0, product=2.0):
            steps, operations = plans[pair]
            prefix = steps + 1 + first[pair[0]]**hazard * operations * product
            return prefix * square_days + both[pair]**hazard * full_days

        best = min(plans, key=average)
        days = average(best)
        row = projection(denominator, days)
        row.update(b1=best[0], b2=best[1], rejection=1 - both[best],
                   direct_ratio=full_days / budget, staged_ratio=days / budget,
                   margin_hours=24 * (budget - days),
                   ratio_with_checks=1.02 * days / budget,
                   ratio_lower_hazard=average(best, hazard=0.9) / budget,
                   ratio_costly_products=average(best, product=3.0) / budget)
        results[str(bits)] = row
    return dict(mersenne=reference, phi10=direct, direct_break_even_bits=51 * sample["cost_ratio"],
                trial_bits_completed=observed["hi"], schedules_per_depth=len(plans),
                hypothetical_pm1=results)


if __name__ == "__main__":
    require(sys.argv[1:] in ([], ["--record"]), "usage: discovery.py [--record]")
    comparison = compare()
    if sys.argv[1:]:
        with (HERE / "discovery.json").open("x") as output:
            json.dump(comparison, output, indent=2, allow_nan=False)
            output.write("\n")
    require(read("discovery.json") == comparison, "comparison changed")
    for family in ("mersenne", "phi10"):
        print(family, comparison[family])
    for depth, values in comparison["hypothetical_pm1"].items():
        print(depth, values["b1"], values["b2"],
              *(round(values[key], 5) for key in ("rejection", "days", "t4_years_50",
                "staged_ratio", "ratio_with_checks", "margin_hours")))
