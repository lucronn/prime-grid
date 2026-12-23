"""Replay the new trial-factor band, then estimate the cost of a P-1 filter."""
from array import array
from collections import Counter
import gzip
from hashlib import sha256
import json
from math import exp, gcd, isqrt, log2
from pathlib import Path
import re
import sys

here = Path(__file__).resolve().parent
race = here.parent
source = race.parents[1]/"prime-candidate-shortcut/20261215"
sys.path.insert(0, str(race/"gfn24/products"))
from pretest import b1, D, lcm_exponent, trace
from gfn_quartets import L, SIZE, require
from rank_public_effort import GAMMA, pm1_model


def first_factors():
    doc = json.loads((here/"through44-summary.json").read_bytes())["result"]
    raw = gzip.decompress((here/"through44-factors.u32le.gz").read_bytes())
    require(sha256(raw).hexdigest() == doc["factor_sha256"], "ledger digest")
    factors = array("I")
    factors.frombytes(raw)
    if sys.byteorder != "little":
        factors.byteswap()
    require(len(factors) == SIZE and factors.count(0) == doc["unclassified"], "ledger count")
    band = Counter(t for t in factors if t >= 1 << 17)
    require(max(band) < 1 << 21, "unexpected divisor")
    return doc, band


def replay(band, exponent, b2):
    counts = Counter()
    for t, multiplicity in band.items():
        # q-1 = 2L*t. For t <= B1, q-1 divides E by construction.
        if t <= b1:
            counts["first"] += multiplicity
            continue
        # For B1 < t < 2*B1, two coprime factors > 1 suffice to
        # show t divides the LCM. Only prime powers need a large GCD.
        require(t < 2*b1, "expand the prime-power check for this interval")
        r = next((d for d in range(2, isqrt(t)+1) if t % d == 0), t)
        other = t
        while other % r == 0:
            other //= r
        if other > 1:
            counts["first"] += multiplicity
            continue
        q = 2*L*t+1
        power = pow(3, exponent % (q-1), q)
        rem = (q-1)//gcd(exponent, q-1)
        require(pow(power, rem, q) == 1, "bad order reduction")
        if power == 1:
            counts["first"] += multiplicity
        elif b1 < rem <= b2 and all(rem % r for r in range(2, isqrt(rem)+1)):
            center = (rem+D//2)//D * D
            offset = abs(rem-center)
            require(0 < offset < D//2 and gcd(offset, D) == 1, "unexpected prime")
            require(trace(power, center, q) == trace(power, offset, q), "missing trace")
            counts["second"] += multiplicity
        else:
            counts["miss"] += multiplicity
    require(counts.total() == band.total(), "band coverage mismatch")
    return dict(counts)


def evaluate():
    doc, band = first_factors()
    ranked = json.loads((source/"effort-ranking.json").read_bytes())
    model = source/"pm1prob.c"
    require(sha256(model.read_bytes()).hexdigest() == ranked["pm1_source_sha256"], "model changed")
    survival = pm1_model(model)
    exponent = 2*L*lcm_exponent()
    require((exponent & -exponent) == 1 << 43 and L > 43, "order separation")
    first_steps = exponent.bit_length()-1
    # Smallest candidate gives the most favorable estimate of the long chain.
    b = doc["first"]["B"]
    steps = int(L*log2(b))-1
    first = survival(L, 44, b1, b1)
    schedule = (race/"stage2-count.log").read_text().splitlines()
    require(schedule[0].startswith(f"# B1={b1} ") and schedule[-1].startswith("# PASS"), "bad schedule")
    plans = []
    for line in schedule:
        if line.startswith("#"):
            continue
        b2, d, babies, primes, singles, pairs, terms, start, end, _, jumps, work = map(int, line.split()[:12])
        if d != D:
            continue
        require(babies == 24 and primes == singles+2*pairs and terms == singles+pairs
                and end-start == jumps and work == terms+jumps, "bad work count")
        survive = survival(L, 44, b1, b2)
        cost = first_steps + first*2*work + survive*steps
        plans.append(dict(b2=b2, stage_two_operations=work, survive=survive,
                          equivalent_squares=cost, fraction_of_full=cost/steps))
    require(len(plans) == 11, "incomplete comparison")
    best = min(plans, key=lambda plan: plan["equivalent_squares"])
    b2 = best["b2"]
    observed = replay(band, exponent, b2)
    previous = doc["unclassified"]+band.total()
    require(previous == json.loads((here/"summary.json").read_bytes())["result"]["unclassified"],
            "mismatch with earlier band")
    calibration = dict(earlier_pool=previous, new_factors=band.total(), distinct_q=len(band),
                       guaranteed=observed,
                       observed=(observed["first"]+observed["second"])/previous,
                       modeled=1-survival(L, 40, b1, b2)/best["survive"])
    current = ranked["current"]
    tuning = json.loads((race/"cuda-tune/report.json").read_bytes())
    trial, = [row for row in tuning["trials"] if row["mode"] == "baseline"]
    durations = [float(s) for s in re.findall(r"^SECONDS \d+ ([\d.]+)$", trial["log"], re.M)]
    require(len(durations) == 2 and current["exponent"] == 332268407, "wrong T4 trial")
    baseline_ms = 1000*sum(durations)/4096
    denominator = L*log2(b)/(exp(GAMMA)*44)
    target_ms = baseline_ms*current["exponent"]*current["odds_denominator"] / (
        best["equivalent_squares"]*denominator)
    return dict(calibration=calibration, b1=b1, stage_one_steps=first_steps,
                stage_one_survival=first, minimum_long_steps=steps, best=best,
                t4_mersenne_ms=baseline_ms, break_even_ms=target_ms,
                best_rough_denominator=denominator, after_pm1=denominator*best["survive"],
                rough_worst_denominator=L*log2(doc["last"]["B"])/(exp(GAMMA)*44),
                all_plans=plans)


if __name__ == "__main__":
    results = evaluate()
    path = here/"bounded-comparison.json"
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as out:
            json.dump(results, out, indent=2)
    else:
        require(len(sys.argv) == 1 and results == json.loads(path.read_bytes()), "comparison changed")
    print({k: v for k, v in results.items() if k != "all_plans"})
