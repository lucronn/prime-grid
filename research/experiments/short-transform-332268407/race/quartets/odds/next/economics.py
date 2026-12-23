"""Estimate rank 1366 arithmetic cost from T4 timings or supplied mixed_ms plain_ms.

The comparison starts after trial factoring. The P-1 model charges a mixed
step for each stage-one bit and two per stage-two product or giant step by
default. GCDs, setup, proof checks and recovery are outside the estimate.
The 50% counts assume independent, equal-quality candidates, and they do
not imply that the available candidate pool has that many entries.
"""
import argparse
from hashlib import sha256
import json
from math import ceil, exp, isclose, isfinite, log, log1p, log2
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from sensitivity import DAY, RANKED, WORK, pm1_model, require, schedules
from rank_public_effort import GAMMA

RANK = 1366
TF = 61
B1 = 1_500_000
B2 = 50_000_000


def read(path):
    return json.loads(path.read_bytes())


def candidate():
    report = read(WORK/"tf/next/summary.json")
    row, = [r for r in report["candidates"] if r["rank"] == RANK]
    prefix = read(WORK/"next-prefix/prefixes.json")[str(RANK)]
    require(report["survivor"] == RANK and row["completed_bits"] == TF
            and not row.get("factor"), "TF61 status changed")
    require(all(row[k] == prefix[k] for k in ("B", "rank", "indices", "digits"))
            and prefix["B"] == 82375531 << 53 and prefix["L"] == 1 << 22
            and prefix["digits"] == 100119664 and prefix["witness"] == 3,
            "different Proth candidate")
    require(prefix["mixed"]+prefix["plain"] == prefix["steps"] == 332590323,
            "incorrect exponent length")
    return prefix


def timing(prefix, mixed_ms, plain_ms):
    def options(node, name):
        if not isinstance(node, dict):
            return
        if "rank" in node:
            require(int(node["rank"]) == RANK, "timing rank changed")
        if "B" in node:
            require(int(node["B"]) == prefix["B"], "timing base changed")
        if "mixed_ms" in node and "plain_ms" in node:
            yield name, float(node["mixed_ms"]), float(node["plain_ms"])
        else:
            for key, sub in node.items():
                yield from options(sub, f"{name}.{key}")

    if mixed_ms is None:
        path = WORK/"cuda-next/summary.json"
        modes = list(options(read(path), "summary"))
        source = dict(file=str(path.relative_to(WORK)), sha256=sha256(path.read_bytes()).hexdigest())
    else:
        modes = [("manual", mixed_ms, plain_ms)]
        source = dict(file=None)
    require(modes and all(isfinite(t) and t > 0 for _, a, b in modes for t in (a, b)),
            "expected positive mixed_ms and plain_ms")
    def duration(mode):
        return mode[1]*prefix["mixed"]+mode[2]*prefix["plain"]
    best = min(modes, key=duration)
    return dict(**source, mode=best[0], mixed_ms=best[1], plain_ms=best[2],
                weighted_ms=duration(best)/prefix["steps"], full_days=duration(best)/DAY)


def trials50(denominator):
    return ceil(log(0.5)/log1p(-1/denominator))


def evaluate(mixed_ms=None, plain_ms=None):
    prefix = candidate()
    sample = timing(prefix, mixed_ms, plain_ms)
    baseline = read(WORK/"bounded-comparison.json")
    mers = read(HERE.parent/"result.json")["mersenne"]
    model = RANKED/"pm1prob.c"
    require(sha256(model.read_bytes()).hexdigest() == read(RANKED/"effort-ranking.json")["pm1_source_sha256"],
            "changed P-1 smoothness table")
    steps, operations = schedules(baseline)[B1, B2]
    require(operations == 2743710, "different stage-two operation count")
    survival = pm1_model(model)
    length = prefix["L"]
    first = survival(length, TF, B1, B1)
    both = survival(length, TF, B1, B2)
    prior = read(HERE.parent/"sensitivity.json")["depths"][str(TF)]["best"]
    require((prior["b1"], prior["b2"]) == (B1, B2) and isclose(1-first, prior["first_rejection"])
            and isclose(1-both, prior["total_rejection"]), "different screening model")

    one_in = length*log2(prefix["B"])/(exp(GAMMA)*TF)
    tf_count = trials50(one_in)
    m_days = mers["p"]*baseline["t4_mersenne_ms"]/DAY
    reference = {}
    for key, field in (("mertens", "rough_denominator"), ("gimps", "original_denominator")):
        denominator = mers[field]
        reference[key] = dict(one_in=denominator, tests_50=trials50(denominator),
                              days_per_test=m_days, days_per_prime=m_days*denominator)

    def costs(product=2.0, hazard=1.0, overhead=0.0, screen=True):
        # Hazard changes the Poisson factor rate, hence exponentiates survival.
        reach_second = first**hazard if screen else 0.0
        reach_full = both**hazard if screen else 1.0
        extra = steps+reach_second*operations*product if screen else 0.0
        average = (extra*sample["mixed_ms"]/DAY + reach_full*sample["full_days"])*(1+overhead)
        squares = (extra+reach_full*prefix["steps"])*(1+overhead)
        comparisons = {}
        for key, ref in reference.items():
            target = ref["days_per_prime"]/one_in
            comparisons[key] = dict(ratio=average/target, extra_hours=(target-average)*24,
                                    equal_step_break_even_ms=target*DAY/squares,
                                    weighted_break_even_ms=sample["weighted_ms"]*target/average)
        return dict(days_per_tf_survivor=average, days_per_prime=average*one_in,
                    one_in_among_full_tests=one_in*reach_full,
                    full_tests_50_conditional=trials50(one_in*reach_full),
                    expected_full_tests_for_tf_pool_50=tf_count*reach_full,
                    device_years_50=average*tf_count/365.25, comparison=comparisons)

    variants = {}
    for label, product, hazard, overhead in (
            ("cheap_products", 1.0, 1.0, 0.0), ("costly_products", 3.0, 1.0, 0.0),
            ("lower_factor_rate", 2.0, 0.9, 0.0), ("higher_factor_rate", 2.0, 1.1, 0.0),
            ("extra_checks", 2.0, 1.0, 0.02), ("lower_rate_plus_checks", 2.0, 0.9, 0.02)):
        run = costs(product, hazard, overhead)
        variants[label] = dict(product_equivalent=product, hazard_scale=hazard,
                               fractional_overhead=overhead, days_per_prime=run["days_per_prime"],
                               ratios={k: v["ratio"] for k, v in run["comparison"].items()})
    return dict(candidate={k: prefix[k] for k in ("rank", "B", "digits", "L", "mixed", "plain", "steps")},
                tf_bits=TF, tf_one_in=one_in, tf_survivors_50=tf_count, timing=sample,
                screening=dict(b1=B1, b2=B2, stage_one_steps=steps, stage_two_operations=operations,
                               product_equivalent=2, after_first=first, after_both=both),
                mersenne_exponent=mers["p"], mersenne=reference, tf_only=costs(screen=False),
                staged=costs(), sensitivity=variants)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mixed_ms", type=float, nargs="?")
    parser.add_argument("plain_ms", type=float, nargs="?")
    parser.add_argument("--record", action="store_true", help="save comparison.json once")
    args = parser.parse_args()
    if (args.mixed_ms is None) != (args.plain_ms is None):
        parser.error("supply both timings or omit both for the CUDA summary")
    report = evaluate(args.mixed_ms, args.plain_ms)
    if args.record:
        with (HERE/"comparison.json").open("x") as out:
            json.dump(report, out, indent=2, allow_nan=False)
    print(json.dumps(report, indent=2, allow_nan=False))
