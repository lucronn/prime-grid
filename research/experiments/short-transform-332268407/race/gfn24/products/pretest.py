"""Replay a two-stage P-1 filter on the measured factors and price the long tests."""
import gzip
import json
from math import exp, expm1, fsum, gcd, isqrt, log1p, log2, prod
from pathlib import Path
import sys

import run
from run import L, digest, here, require, stride
from sieve import project

sys.path.insert(0, str(project))
from rank_public_effort import GAMMA, pm1_model

race = here.parents[1]
archive = race.parents[1] / "prime-candidate-shortcut/20261215"
model = archive / "pm1prob.c"
ledger = race / "stage2-count.log"
proof = here.parent / "proof/results.json"
ranked = archive / "effort-ranking.json"
mersenne = race / "parity/product/replay.json"
result = here / "pretest-bounded.json"
b1 = 2_000_000
D = 210


def lcm_exponent():
    flags = bytearray([1]) * (b1 + 1)
    for p in range(2, isqrt(b1) + 1):
        if flags[p]:
            flags[p*p::p] = bytes(len(range(p*p, b1 + 1, p)))
    terms = []
    for p in range(2, b1 + 1):
        if flags[p]:
            power = p
            while power*p <= b1:
                power *= p
            terms.append(power)
    require(len(terms) == 148933, "prime count mismatch")
    # Balanced products avoid repeatedly multiplying by a large integer.
    while len(terms) > 1:
        terms = [prod(terms[i:i+64]) for i in range(0, len(terms), 64)]
    return terms[0]


def historical_pairs(report):
    # Replay from the 48-bit cutoff. Include later factors of a base even
    # if an earlier band had already rejected it. Count each base only once.
    rejected = {int(b): q for b, q in report["first_factor"].items() if q > 1 << 48}
    pairs = set()
    for i in range(2, report["totals"]["bands"]):
        data = json.loads(gzip.decompress((here / f"interval-{i:02d}.json.gz").read_bytes()))
        raw = data["lines"][-1].split()
        for k, j in zip(raw[5::2], raw[6::2], strict=True):
            b = run.products[int(j)]
            if b in rejected:
                pairs.add((b, 1 + stride*int(k)))
    require(all((b, q) in pairs for b, q in rejected.items()), "missing first factor")
    require(len(rejected) + len(report["survivors"]) == report["bands"][1]["remaining"],
            "wrong historical population")
    return sorted(pairs)


def trace(a, j, q):
    return (pow(a, j, q) + pow(a, -j, q)) % q


def replay(pairs, b2, exponent):
    first, second = set(), set()
    by_q = {}
    for b, q in pairs:
        require(1 << 48 < q < 1 << 56 and pow(b, L, q) == q - 1, "bad factor")
        if q not in by_q:
            k = (q - 1) // stride
            # For prime q, raising 3 to E = 2L*lcm(1,...,B1) reduces
            # modulo q-1. The order of the result divides k/gcd(k,lcm).
            a = pow(3, stride * (exponent % k), q)
            rem = k // gcd(k, exponent)
            require(pow(a, rem, q) == 1, "bad order bound")
            stage = 0
            if a == 1:
                stage = 1
            elif b1 < rem <= b2 and all(rem % d for d in range(2, isqrt(rem)+1)):
                center = (rem + D//2) // D * D
                offset = abs(rem-center)
                require(0 < offset < D//2 and gcd(offset, D) == 1, "bad trace offset")
                require(trace(a, center, q) == trace(a, offset, q), "missed trace hit")
                stage = 2
            by_q[q] = dict(stage=stage, residual=rem, power=a)
        stage = by_q[q]["stage"]
        if stage == 1:
            first.add(b)
        if stage == 2:
            second.add(b)
    # Only guaranteed primes in (B1,B2] are used in stage two.
    # Incidental hits from composite partners of paired primes are omitted.
    return dict(pairs=len(pairs), distinct_q=len(by_q), bases=len({b for b, q in pairs}),
                direct=len(first), extra=len(second-first), total=len(first | second),
                checks={str(q): by_q[q] for q in sorted(by_q)})


def plans(survival, steps, prefix):
    rows = []
    lines = ledger.read_text().splitlines()
    require(lines[0].startswith(f"# B1={b1} ") and lines[-1].startswith("# PASS"), "bad ledger")
    stage_one = survival(L, 56, b1, b1)
    for line in lines:
        if line.startswith("#"):
            continue
        b2, d, babies, primes, singles, pairs, terms, start, end, centers, jumps, work = (
            map(int, line.split()[:12]))
        if d != D:
            continue
        require(babies == 24 and singles + 2*pairs == primes and singles + pairs == terms
                and end-start == jumps and terms + jumps == work, "bad trace schedule")
        # p in pm1_model stands for the progression parameter in q=2pk+1.
        # The GFN case uses p=L. A trace product is priced at two squares.
        remain = survival(L, 56, b1, b2)
        cost = prefix + stage_one*2*work + remain*steps
        rows.append(dict(b2=b2, operations=work, first_reject=1-stage_one, reject=1-remain,
                         saving=1-cost/steps, speedup=steps/cost))
    require(len(rows) == 11, "incomplete plans")
    return rows


def evaluate():
    report = run.summary()
    require(report == json.loads((here/"summary.json").read_bytes()), "sieve summary mismatch")
    bases = report["survivors"]
    benchmark = json.loads(proof.read_bytes())["summary"]
    require(benchmark["length"] == L and benchmark["through_56_sha256"] == digest(here.parent/"band-09.json"),
            "unrelated benchmark")
    ranking = json.loads(ranked.read_bytes())
    require(digest(model) == ranking["pm1_source_sha256"], "unrecognized probability table")
    survive = pm1_model(model)
    exponent = lcm_exponent()
    e = stride*exponent
    require((e & -e) == 1 << 45 and L > 45, "insufficient order separation")
    steps = benchmark["prefix_steps"] + benchmark["pure_steps"]
    rows = plans(survive, steps, e.bit_length()-1)
    best = max(rows, key=lambda row: row["saving"])
    b2 = best["b2"]
    history = replay(historical_pairs(report), b2, exponent)
    start = report["bands"][1]["remaining"]
    history.update(initial=start, observed=history["total"]/start,
                   predicted=1-survive(L, 48, b1, b2)/survive(L, 56, b1, b2),
                   predicted_direct=1-survive(L, 48, b1, b1)/survive(L, 56, b1, b1))
    # Conditional rough-number heuristic. All local filters through 2^56
    # have already been applied to this population.
    odds = [exp(GAMMA)*56/(L*log2(b)) for b in bases]
    days = benchmark["projection_days"]
    bound = benchmark["product"]
    fits = sum(L*(b//2 + 25)**2 < bound for b in bases)
    chance = dict(expected=fsum(odds), independent=-expm1(fsum(log1p(-p) for p in odds)),
                  best_denominator=1/max(odds), worst_denominator=1/min(odds),
                  within_benchmark_crt_bound=fits, per_test_days=days,
                  annual_expected_before=365.25*fsum(odds)/(len(bases)*days),
                  annual_expected_after=365.25*fsum(odds)*best["speedup"]/(len(bases)*days))
    current = ranking["current"]
    timed = json.loads(mersenne.read_bytes())
    require(current["exponent"] == 332268407 and timed["end"] - timed["origin"] == 2048
            and timed["products"] == 32 and timed["recoveries"] == 0, "unexpected replay")
    days_m = current["exponent"] * timed["seconds"] / 2048 / 86400
    annual_m = 365.25 / (days_m * current["odds_denominator"])
    relative = dict(mersenne_days=days_m, mersenne_annual_expected=annual_m,
                    average_screened_days=days * (1-best["saving"]),
                    speed_needed=annual_m/chance["annual_expected_after"],
                    break_even_days=days_m * current["odds_denominator"] * fsum(odds)/len(odds))
    paths = [Path(__file__), here/"summary.json", model, project/"rank_public_effort.py",
             ledger, proof, ranked, mersenne]
    return dict(inputs={p.name: digest(p) for p in paths}, candidates=len(bases), chance=chance,
                b1=b1, D=D, stage_one_steps=e.bit_length()-1, full_steps=steps,
                best=best, plans=rows, replay=history, comparison=relative)


if __name__ == "__main__":
    require(sys.argv[1:] in ([], ["--record"]), "bad option")
    doc = evaluate()
    if sys.argv[1:]:
        run.save(result, doc)
    elif result.is_file():
        require(doc == json.loads(result.read_bytes()), "pretest mismatch")
    print(doc["chance"])
    print(doc["comparison"])
    print(doc["stage_one_steps"], doc["best"])
    print({k: v for k, v in doc["replay"].items() if k != "checks"})
