"""Verify the scaled plans, replay the known divisor and estimate incremental savings."""
import csv
from datetime import datetime
from hashlib import sha256
import json
from math import ceil, expm1, gcd, log, log1p
from pathlib import Path
from statistics import median
import sys

root = Path(__file__).resolve().parent
evidence = root.parents[1] / "prime-candidate-shortcut/20261215"
sys.path.insert(0, str(Path.home() / "Projects/eff-prime-search"))
from rank_public_effort import pm1_model


def check(good, reason):
    if not good:
        raise ValueError(reason)


def compare(orders):
    counts = {}
    summary = []
    controls = set()
    for kind, *values in csv.reader((root/"stage2-scaled.csv").read_text().splitlines()):
        if kind == "trial":
            b1, b2, capacity, d, g, m, total, pairs, low, high, setup, cost = map(int, values)
            check(2*pairs <= total and cost == total - pairs + 2*(high-low) + setup,
                  "inconsistent operation count")
            key = b1, b2, capacity, d, g
            check(key not in counts, "duplicate trial")
            counts[key] = cost, m
        elif kind == "control":
            b1, b2, d, g, m, r, k, n = map(int, values)
            row, = [c for c in orders[str(b1)]["controls"] if c["r"] == r]
            x, q = int(row["x"]), int(row["q"])
            check(b1 < r <= b2 and 0 < n < m and gcd(n,d) == 1 and abs(k*d-r) == g*n
                  and x != 1 and pow(x, (k*d)**2, q) == pow(x, (g*n)**2, q),
                  "historical power mismatch")
            controls.add((b1,b2,d,g,m,r))
        else:
            check(kind == "pass", "unknown record")
            b1, b2, cap, d0, old, d1, g, new = map(int, values[:-1])
            trials = {k[3:]: v for k,v in counts.items() if k[:3] == (b1,b2,cap)}
            check(min(v[0] for (_,s),v in trials.items() if s == 1) == old
                  and min(v[0] for v in trials.values()) == new, "invalid minimum")
            historical = orders[str(b1)]["controls"]
            for d, scale, cost in ((d0,1,old),(d1,g,new)):
                actual, m = trials[d,scale]
                check(cost == actual, "incorrect best plan")
                check(all((b1,b2,d,scale,m,c["r"]) in controls for c in historical
                          if b1 < c["r"] <= b2), "incomplete historical coverage")
            summary.append(dict(b1=b1, b2=b2, capacity=cap, conventional=old, scaled=new,
                                d=d1, g=g, reduction=1-new/old,
                                historical_hits=sum(c["r"] <= b2 for c in historical)))
    check({(r["b1"],r["b2"],r["capacity"]) for r in summary} ==
          {(a,b,c) for a in [1780000,2000000] for b in [20000000,30000000]
           for c in [4,12,24,48,96]}, "missing comparisons")
    return len(counts), summary


def replay_gpu(orders):
    control, = [c for c in orders["1780000"]["controls"] if c["p"] == 335079413]
    q, r = int(control["q"]), control["r"]
    x = pow(3, (q-1)//r, q)
    check(x != 1 and pow(x,r,q) == 1 and pow(2,335079413,q) == 1, "bad seed")
    y = pow(x,1001**2,q)
    before = 1
    for k in range(111046,111072):
        for n in (1,7,11,13):
            delta = pow(x,(k*30)**2,q) - pow(y,n*n,q)
            if (k,n) == (111071,13):
                check(before != 0 and before*delta % q == 0, "incorrect collision")
            else:
                before = before*delta % q
    log = (root/"scaled-table-control/run.log").read_text().splitlines()
    check([line for line in log if line.startswith("PASS")] == [
        f"PASS base mod q {x}", f"PASS scaled base mod q {y}",
        f"PASS negative control mod q {before}", "PASS positive control mod q 0",
        f"PASS M335079413 q={q} r={r} g=1001 k=111071 n=13"], "incomplete GPU check")
    times = [float(line.split()[2]) for line in log if line.startswith("SAMPLE 24 ")]
    check(len(times) == 6 and min(times) > 0, "missing measurements")
    return median(times)


def project():
    orders = json.loads((root/"stage2-orders.json").read_bytes())
    check(orders["shift"] == 17527 and orders["history_sha256"] ==
          sha256((evidence/"deep-screen.json").read_bytes()).hexdigest(), "wrong sample")
    trials, rows = compare(orders["bounds"])
    best = max(rows, key=lambda item: item["reduction"])
    product_ms = replay_gpu(orders["bounds"])
    ranking = json.loads((evidence/"effort-ranking.json").read_bytes())
    c = ranking["current"]
    p, bits = c["exponent"], c["tf_bits"]
    model = evidence/"pm1prob.c"
    check(sha256(model.read_bytes()).hexdigest() == ranking["pm1_source_sha256"],
          "probability model changed")
    survive = pm1_model(model)
    prior = survive(p,bits,c["b1"],c["b2"])
    reach = survive(p,bits,best["b1"],best["b1"])/prior
    reject = 1-survive(p,bits,best["b1"],best["b2"])/prior
    replay = json.loads((root/"metal-replay/stream.json").read_bytes())
    checked = json.loads((root.parent/"idle-stream/checked-000017527.json").read_bytes())
    check(checked["hashes"] == replay["metal"]["hashes"] == replay["marin"]["hashes"]
          and checked["step"] == orders["shift"], "checkpoint mismatch")
    per_step = checked["runtime_seconds"]/(checked["step"]-checked["start"])
    # Only the stage-two count changes. Both plans pay for the same
    # stage-one work and GCDs. Extrapolate the small GPU control's rate.
    saved = reach*(best["conventional"]-best["scaled"])*product_ms/1000
    relative = saved/((p-checked["step"])*per_step)
    reports = (root/"nearby-prp.csv").read_text().splitlines()
    data = list(csv.DictReader(reports[1:]))
    check(reports[0] == "8 Verified PRP test results" and len(data) == 8
          and all(332192807 <= int(x["Exponent"]) <= 335544234 and
                  x["Computer name"] == "p620-rtx5090" and ";prpll;" in x["Software"]
                  for x in data), "unexpected external reports")
    dates = sorted(datetime.fromisoformat(row["Date found"]) for row in data)
    hours = [(b-a).total_seconds()/3600 for a,b in zip(dates,dates[1:])]
    tests = ceil(log(.5)/log1p(-1/c["odds_denominator"]))
    yearly = 365.25*24/median(hours)
    return dict(trials=trials, comparisons=rows, product_ms=product_ms,
                largest_relative_reduction=best, stage_two_reached=reach,
                modeled_rejection=reject, estimated_extra_seconds_saved=saved,
                estimated_fraction_of_remaining_prp=relative, local_days=p*per_step/86400,
                external_intervals_hours=hours, external_median_hours=median(hours),
                external_rate_over_mac=p*per_step/(3600*median(hours)),
                independent_equal_odds_median_tests=tests,
                years_at_external_median=tests/yearly,
                one_year_chance_at_external_median=-expm1(yearly*log1p(-1/c["odds_denominator"])))


if __name__ == "__main__":
    print(json.dumps(project(), indent=2))
