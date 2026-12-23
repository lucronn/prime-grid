"""Verify the historical trace log and estimate time saved on M332268407."""
import hashlib
import json
from math import isqrt
from pathlib import Path
import statistics
import sys

here = Path(__file__).resolve().parent
evidence = here.parents[1] / "prime-candidate-shortcut/20261215"
sys.path.insert(0, str(Path.home() / "Projects/eff-prime-search"))
from rank_public_effort import pm1_model


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_trace():
    trial = here / "planar-limbs-compact-checked-read-trace"
    path = trial / "trace.log"
    log = path.read_text().splitlines()
    history = json.loads((evidence / "deep-screen.json").read_bytes())
    control, = [c for c in history["certificates"] if c["p"] == 335079413]
    q = int(control["q"])
    r = control["extra_prime"]
    center = round(r / 30) * 30
    primes = [n for n in range(center-14, center+16)
              if all(n % d for d in range(2, isqrt(n)+1))]
    if (primes != [3319103, 3319109, 3319117, 3319123] or r != center + 7
            or pow(2, control["p"], q) != 1 or (q-1) % r):
        raise ValueError("historical interval mismatch")
    a = pow(3, (q-1)//r, q)
    if a == 1 or pow(a, r, q) != 1 or pow(a, center-7, q) == 1:
        raise ValueError("wrong historical base order")
    traces = {}
    for i in (1, 7, 13, 30, center):
        value = (pow(a, i, q) + pow(a, -i, q)) % q
        if f"PASS V_{i} mod q {value}" not in log:
            raise ValueError(f"trace mismatch at {i}")
        traces[i] = value
    g = traces[center]
    prefix = g * (g-traces[1]) * (g-traces[13]) % q
    if not prefix or prefix*(g-traces[7]) % q:
        raise ValueError("factor check failed")
    expected = ["PASS guarded overflow replay against GMP",
                f"PASS before pair mod q {prefix}",
                "PASS full product versus normalized differences",
                f"PASS known divisor {q} of M{control['p']} and nonzero stage-two product, paired {center-7} {center+7}",
                "PASS 36 timed products"]
    if any(line not in log for line in expected):
        raise ValueError("incomplete or failed GPU run")
    times = {"normalized": {}, "spectral": {}}
    for line in log:
        if line.startswith("SAMPLE "):
            _, index, variant, elapsed = line.split()
            group = times[variant]
            if int(index) in group or not 0 < float(elapsed) < 10000:
                raise ValueError("invalid timing")
            group[int(index)] = float(elapsed)
    if any(set(group) != set(range(6)) for group in times.values()):
        raise ValueError("incomplete pairs")
    medians = {name: statistics.median(group.values()) for name, group in times.items()}
    faster = sum(times["spectral"][j] < times["normalized"][j] for j in range(6))
    return dict(control=control, primes=primes, log_sha256=sha(path), binary_sha256=sha(trial/"trace"),
                ms_per_product=medians, wins_in_six_pairs=faster,
                reduction=1-medians["spectral"]/medians["normalized"])


def project(trial):
    ranking = json.loads((evidence / "effort-ranking.json").read_bytes())
    current = ranking["current"]
    p, tf = current["exponent"], current["tf_bits"]
    model = evidence / "pm1prob.c"
    if (sha(model) != ranking["pm1_source_sha256"] or
            (p, tf, current["b1"], current["b2"]) != (332268407, 82, 100000, 1000000)):
        raise ValueError("unexpected screen history")
    survive = pm1_model(model)
    prior = survive(p, tf, current["b1"], current["b2"])
    stage_one = survive(p, tf, 2000000, 2000000) / prior
    history = json.loads((here / "control-results.json").read_bytes())
    source = evidence / "deep-screen.json"
    if (history["source_sha256"] != sha(source) or history["b1"] != 2000000
            or len(history["controls"]) != 31):
        raise ValueError("historical control set changed")
    historical_total = len(history["controls"]) + json.loads(source.read_bytes())["untested"]
    counts = (here / "schedule-check.log").read_text().splitlines()
    if ("bits=2885586" not in counts[0] or "width=8192" not in counts[-3]
            or not counts[-1].endswith("additional_operations=571163")):
        raise ValueError("unexpected stage-one ledger")
    remaining, shared, extra = p - 15543, 2885586, 571163
    square_ms = json.loads((here / "fused-15607/check.json").read_bytes())["med8_ms"]
    # Charge one square per extra stage-one operation and use the six-term
    # timing as a proxy for each trace product and giant update. Assume one
    # GCD at each stage boundary. Exclude their cost, setup, I/O and proof.
    full_ms = remaining * square_ms
    saved_per_hit = (remaining - shared) * square_ms
    ledger = here / "stage2-count.log"
    lines = ledger.read_text().splitlines()
    if not lines[-1].startswith("# PASS"):
        raise ValueError("unverified stage-two ledger")
    rows = []
    for line in lines:
        if line.startswith("#"):
            continue
        b2, d, babies, primes, singles, pairs, terms, first, last, active, steps, ops = (
            map(int, line.split()[:12]))
        if (2*pairs + singles != primes or pairs + singles != terms or
                last - first != steps or terms + steps != ops or not 0 < active <= steps + 1):
            raise ValueError("inconsistent coverage")
        hit = 1 - survive(p, tf, 2000000, b2) / prior
        historical_hits = sum(row["extra_prime"] <= b2 for row in history["controls"])
        historical_model = 1 - survive(335079413, 81, 2000000, b2)
        credit = hit * saved_per_hit - extra * square_ms
        def net(ms):
            return (credit - stage_one * ops * ms) / full_ms
        typical = trial["ms_per_product"]["spectral"]
        rows.append(dict(b2=b2, wheel=d, babies=babies, primes=primes, paired_terms=pairs,
                         trace_products=terms, giant_updates=steps, terms_per_center=terms/active,
                         historical_hits=historical_hits, historical_tf81_model=historical_model,
                         conditional_hit=hit, estimated_net_saving=net(typical),
                         saving_if_25pct_slower=net(1.25*typical)))
    if len({(row["b2"], row["wheel"]) for row in rows}) != 44:
        raise ValueError("incomplete bound comparison")
    return dict(p=p, trial_factor_bits=tf, square_ms=square_ms, stage_one_hit=1-stage_one,
                stage_one_net=((1-stage_one)*saved_per_hit-extra*square_ms)/full_ms,
                ledger_sha256=sha(ledger), historical_tf81_total=historical_total, estimates=rows)


if __name__ == "__main__":
    trial = read_trace()
    print(json.dumps(dict(trial=trial, model=project(trial)), indent=2))
