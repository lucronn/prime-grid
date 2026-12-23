"""Compare trial depth and P-1 schedules with measured T4 arithmetic.

The costs here are per trial-factor survivor. Multiplying by its conditional
odds denominator gives modeled arithmetic time per prime. Budget margins
are the available time for a deeper trial sieve, checks, GCD and other work
at the same price of device time. They are not observed runtimes.
"""
from bisect import bisect_right
from hashlib import sha256
import json
from math import isclose, isqrt, prod
from pathlib import Path
from statistics import mean
import sys

from odds import HERE, WORK, RANKED, L, pm1_model, require

DAY = 86_400_000
DEPTHS = (46, 54, 56, 58, 60, 61)
B1S = range(750_000, 2_500_001, 125_000)
ANCHOR = 2_000_000
D = 210


def prefix_counts():
    """Exact first-stage exponent lengths and changes to the B1=2M ledger.

    A paired trace changes the count by one if its smaller prime enters
    or leaves the interval. All eligible upper partners are below every B2.
    """
    end = max(B1S) + 2*D
    flags = bytearray([1])*(end+1)
    flags[:2] = bytes(2)
    for p in range(2, isqrt(end)+1):
        if flags[p]:
            flags[p*p::p] = bytes(len(range(p*p, end+1, p)))
    primes = [i for i, ok in enumerate(flags) if ok]
    higher = []
    smaller = []
    for p in primes:
        power = p*p
        while power <= max(B1S):
            higher.append((power, p))
            power *= p
        if 7 < p <= max(B1S):
            gap = (-p) % D
            if gap < D//2 and flags[p+2*gap]:
                smaller.append(p)
    result = {}
    exponent = 2*L
    prev = first = 0
    for b1 in B1S:
        last = bisect_right(primes, b1)
        factors = primes[first:last] + [p for a, p in higher if prev < a <= b1]
        while len(factors) > 1:
            factors = [prod(factors[i:i+64]) for i in range(0, len(factors), 64)]
        exponent *= factors[0]
        result[b1] = dict(steps=exponent.bit_length()-1, primes=last,
                          pairs=bisect_right(smaller, b1), center=(primes[last]+D//2)//D)
        first, prev = last, b1
    require(result[ANCHOR]["steps"] == 2885579 and result[ANCHOR]["primes"] == 148933,
            "incorrect anchor")
    return result


def schedules(baseline):
    prefix = prefix_counts()
    anchor = prefix[ANCHOR]
    lines = (WORK.parent/"stage2-count.log").read_text().splitlines()
    require(lines[-1].startswith("# PASS"), "missing stage-two count checks")
    table = {}
    for line in lines:
        if line.startswith("#"):
            continue
        b2, d, babies, primes, singles, pairs, terms, start, end, _, steps, total = (
            map(int, line.split()[:12]))
        if d != D or b2 < 20_000_000:
            continue
        require(babies == 24 and singles+2*pairs == primes and terms == singles+pairs
                and start == anchor["center"] and steps == end-start
                and total == terms+steps, "bad trace ledger")
        for b1, row in prefix.items():
            new_primes = primes+anchor["primes"]-row["primes"]
            new_pairs = pairs+anchor["pairs"]-row["pairs"]
            work = new_primes-new_pairs+end-row["center"]
            require(0 < 2*new_pairs < new_primes, "bad interval change")
            table[b1, b2] = (row["steps"], work)
    for plan in baseline["all_plans"]:
        if plan["b2"] >= 20_000_000:
            require(table[ANCHOR, plan["b2"]] ==
                    (baseline["stage_one_steps"], plan["stage_two_operations"]), "anchor differs")
    return table


def measurements(baseline):
    timings = json.loads((WORK/"cuda-lazy/summary.json").read_bytes())["shoup"]
    log = json.loads((WORK/"cuda-lazy/report.json").read_bytes())["log"]
    prefix = json.loads((WORK/"proof-prefix/prefix.json").read_bytes())
    times = {}
    for mode in ("MIXED", "PLAIN"):
        samples = [float(row.split()[-1]) for row in log.splitlines() if row.startswith(mode+" ")]
        require(len(samples) == 6 and mean(samples) == timings[mode.lower()+"_ms"],
                "unexpected Shoup timings")
        times[mode] = samples
    full = prefix["mixed"]*mean(times["MIXED"])+prefix["plain"]*mean(times["PLAIN"])
    require(prefix["steps"] == baseline["minimum_long_steps"] and
            isclose(full/prefix["steps"], timings["average_ms"]), "duration mismatch")
    return dict(full_ms=full, mixed_ms=mean(times["MIXED"]), average_ms=timings["average_ms"],
                short_sample_range_ms=[min(times["PLAIN"]+times["MIXED"]),
                                       max(times["PLAIN"]+times["MIXED"])])


def evaluate():
    baseline = json.loads((WORK/"bounded-comparison.json").read_bytes())
    odds = json.loads((HERE/"result.json").read_bytes())
    mers = odds["mersenne"]
    benchmark = measurements(baseline)
    plans = schedules(baseline)
    source = RANKED/"pm1prob.c"
    require(sha256(source.read_bytes()).hexdigest() ==
            json.loads((RANKED/"effort-ranking.json").read_bytes())["pm1_source_sha256"],
            "unexpected smoothness model")
    survive = pm1_model(source)
    ms = benchmark["mixed_ms"]
    full = benchmark["full_ms"]
    m_test = baseline["t4_mersenne_ms"]*mers["p"]
    # Hold arithmetic and P-1 history fixed when changing just the Mersenne prior.
    rough = m_test*mers["rough_denominator"]
    gimps = m_test*mers["original_denominator"]
    output = {}
    prior_days = None
    prior_depth = None
    for bits in DEPTHS:
        denominator = baseline["best_rough_denominator"]*44/bits
        target = rough/denominator
        stage1 = {b: survive(L, bits, b, b) for b in B1S}
        residual = {pair: survive(L, bits, *pair) for pair in plans}

        def rank(product=2.0, rate=1.0, fixed=None):
            def cost(pair):
                prefix, work = plans[pair]
                return (ms*(prefix+stage1[pair[0]]**rate*product*work)
                        + full*residual[pair]**rate)
            pool = [p for p in plans if fixed is None or p[0] == fixed]
            winner = min(pool, key=cost)
            elapsed = cost(winner)
            return dict(b1=winner[0], b2=winner[1], days=elapsed/DAY,
                        first_rejection=1-stage1[winner[0]]**rate,
                        total_rejection=1-residual[winner]**rate,
                        ratio_common=elapsed/target, ratio_gimps=elapsed*denominator/gimps,
                        overhead_hours=(target-elapsed)*24/DAY,
                        extra_fraction_allowed=target/elapsed-1)

        best = rank()
        original = rank(fixed=ANCHOR)
        if bits == 46:
            require(original["b2"] == odds["deeper_check"]["b2"]
                    and isclose(residual[ANCHOR, original["b2"]], odds["deeper_check"]["after_pm1"]
                                /odds["deeper_check"]["rough_denominator"]), "mismatched 46-bit check")
        sensitivity = {str(x): rank(product=x) for x in (1.0, 1.5, 2.5, 3.0)}
        model = {str(x): rank(rate=x) for x in (0.9, 1.1)}
        # Rate comparison is per expected prime. Depth-specific sieve costs
        # are not available here, so quote the incremental break-even budget.
        row = dict(raw_denominator=denominator, best=best, fixed_2M=original,
                   product_cost=sensitivity, smoothness_hazard=model,
                   common_ratio_two_percent_extra=best["ratio_common"]*1.02)
        if prior_days is not None:
            row["incremental_hours_vs_previous"] = (prior_days*bits/prior_depth-best["days"])*24
        output[str(bits)] = row
        prior_days, prior_depth = best["days"], bits
    return dict(measurement=benchmark, b1_values=list(B1S),
                b2_values=sorted({b for _, b in plans}), depths=output)


if __name__ == "__main__":
    require(sys.argv[1:] in ([], ["--record"]), "usage: sensitivity.py [--record]")
    results = evaluate()
    output = HERE/"sensitivity.json"
    if sys.argv[1:]:
        with output.open("x") as stream:
            json.dump(results, stream, indent=2)
    require(json.loads(output.read_bytes()) == results, "sensitivity changed")
    for bits, row in results["depths"].items():
        b = row["best"]
        print(bits, b["b1"], b["b2"], *(round(b[x], 5) for x in (
            "days", "ratio_common", "ratio_gimps", "overhead_hours")),
            round(row.get("incremental_hours_vs_previous", 0), 4))
