"""Compare CPU and GPU prefixes, both Gerbicz registers, and measured time."""
import json
from math import ceil, log, log1p
import sys

from controller import HERE, LEDGER, NEW, OLD, PLANS, RACE, RATE, RESULT, STANDARD, digest, require


def check_trial(row, cpu):
    p = row["exponent"]
    phase = p % 64
    steps = [phase + n for n in (128, 2048, 4096)]
    ends = [str(i) for i in steps]
    lines = row["log"].splitlines()
    limits = [s.split() for s in lines if s.startswith("PLAN ")]
    require(len(limits) == 1 and limits[0][1:3] == [str(p), row["plan"]]
            and int(limits[0][3]) >= p, "plan too small")
    checks = [s for s in lines if s.startswith("PASS checked segment ")]
    require(checks == [f"PASS checked segment {a}..{b}"
                       for a, b in zip([phase, phase, phase+2048], steps)], "bad segment boundary")
    for label in ("seed", "initial product", "restored residue", "restored Gerbicz product"):
        require(lines.count("PASS "+label) == 1, "missing "+label)
    require(lines.count("PASS cumulative base-3 Gerbicz identity") == 3, "Gerbicz failure")
    hashes = row["hashes"]
    require(set(hashes) == {"27", "28", str(phase), *ends}, "missing endpoints")
    for i, pair in hashes.items():
        require(set(pair) == ({"x", "d"} if int(i) >= phase else {"x"}), "missing register")
        require(all(len(h) == 64 and bytes.fromhex(h).hex() == h for h in pair.values()), "invalid hash")
    for step, expected in cpu[p].items():
        require(hashes[step]["x"] == expected, f"CPU mismatch at {step} for {p}")
    require(hashes[str(phase)]["d"] == hashes[str(phase)]["x"], "initial product mismatch")
    distinct = {h for pair in hashes.values() for h in pair.values()}
    require(len(distinct) == 9, "repeated register")
    timing = [s.split() for s in lines if s.startswith("SECONDS ")]
    seconds = [float(s[2]) for s in timing]
    require([s[1] for s in timing] == ends[1:] and all(0 < t < 85 for t in seconds)
            and sum(seconds) < row["elapsed"], "bad durations")
    return dict(exponent=p, plan=row["plan"], max_exp=int(limits[0][3]), seconds=seconds,
                checked_ms=sum(seconds)*1000/4096)


def verify(report, ledger):
    require(ledger["active"] is None and len(ledger["history"]) == 1, "release pending")
    record = ledger["history"][0]
    meter = record["release_meter"]
    require(meter["rate"] == meter["count"] == 0 and record["peak_rate"] <= RATE, "unexpected rate")
    require(record["archive"] == report["archive"] and record["runner"] == digest(HERE/"remote.py"),
            "source changed")
    control = json.loads((HERE.parent/"prefix/hashes.json").read_bytes())
    require(control["exponent"] == NEW and control["width_bytes"] == (NEW+7)//8
            and control["base"] == 3 and control["order"] == "big", "unexpected CPU reference")
    prior = json.loads((RACE.parent/"scaled/cpu-result.json").read_bytes())
    require(prior["reference_input_sha256"] == digest(RACE.parent/"prp-verified-4151.bin"),
            "old reference changed")
    cpu = {NEW: {str(r["i"]): r["sha256"] for r in control["rows"]},
           OLD: {"55": "223a6a46ef4db71b074da924e68233ba83ef7d4db25adca19a33a17cf72de9d9",
                 "4151": prior["reference_input_sha256"]}}
    require(set(cpu[NEW]) == {"27", "28", "29"}, "missing independent hash")
    accepted = []
    errors = []
    rows = report["trials"]
    require([(row["exponent"], row["plan"]) for row in rows] == PLANS[:len(rows)], "unexpected plan")
    for row in rows:
        if "error" in row:
            errors.append(row)
            continue
        verified = check_trial(row, cpu)
        if row["exponent"] == NEW:
            require(row["hashes"] == rows[0]["hashes"], "cross-plan mismatch")
        accepted.append(verified)
    require(any(r["exponent"] == NEW and r["plan"] != STANDARD for r in accepted),
            "missing cross-plan control")
    fastest = min((r for r in accepted if r["exponent"] == NEW), key=lambda r:r["checked_ms"])
    old, = [r for r in accepted if r["exponent"] == OLD]
    rank = json.loads((HERE.parent / "ranking.json").read_bytes())
    lead = rank["leaders"][0]
    require(lead["p"] == NEW and rank["current"]["p"] == OLD, "ranking changed")
    cost = fastest["checked_ms"]*NEW/1000
    speed = old["checked_ms"]/fastest["checked_ms"]
    median = ceil(log(0.5)/log1p(-1/lead["odds_denominator"]))
    return dict(trials=accepted, errors=errors, fastest=fastest["plan"],
                vs_standard=accepted[0]["checked_ms"]/fastest["checked_ms"],
                relative_discovery_rate=lead["relative_to_remaining"]*speed,
                relative_at_reduced_pm1=rank["relative_at_reduced_pm1"]*speed,
                days=cost/86400, units=cost*record["peak_rate"]/3600,
                equal_odds_tests_for_half=median, one_year_multiplier=median*cost/(86400*365),
                one_year_seconds_per_input=86400*365/median,
                estimated_units_used=ledger["elapsed_estimate"], reported_balance=meter["balance"])


if __name__ == "__main__":
    summary = verify(json.loads(RESULT.read_bytes()), json.loads(LEDGER.read_bytes()))
    file = HERE/"summary.json"
    if sys.argv[1:] == ["--record"]:
        with file.open("x") as out:
            json.dump(summary, out, indent=2)
    if file.exists():
        require(summary == json.loads(file.read_bytes()), "summary differs")
    print(json.dumps(summary, indent=2))
