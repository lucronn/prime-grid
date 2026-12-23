"""Replay the screen, proof checks and arithmetic-only time estimates offline."""
from math import ceil, exp, isclose, log, log1p, log2
import json
import sys

from assemble import HERE, QUARTETS, check, checked_bundle, digest, read
from colab_quartet import proof_timings, verify_bands
from rank_public_effort import GAMMA
import samples

BROAD = QUARTETS.parent/"broad-screen"


def session(files):
    ledger = read(HERE/"budget.json")
    result = read(HERE/"result.json")
    check(ledger["active"] is None and len(ledger["history"]) == 1, "pending allocation")
    lease, = ledger["history"]
    meter = lease["release_meter"]
    check(meter["rate"] == meter["count"] == 0 and not meter["endpoints"]
          and 0 < lease["peak_rate"] <= 1.32 and lease["gpu"] == "T4", "check allocation")
    report = result["report"]
    hashes = {name:digest(source) for name,source in files.items()}
    check(report and hashes == result["sources"] == report["sources"] == lease["sources"]
          and report["digest"] == digest(result["text"]), "source or output changed")
    check(lease["started"] < result["timestamp"] < lease["released"]
          and 0 < report["seconds"] < lease["released"]-lease["started"], "timing mismatch")
    cost = dict(estimated_units=ledger["elapsed_estimate"], metered=ledger["metered"],
                balance=meter["balance"], rate=lease["peak_rate"], active=meter["count"])
    return result["text"], report, cost


def half(one_in, days):
    trials = ceil(log(0.5)/log1p(-1/one_in))
    # Follow the 365-day convention of broad-screen/cuda/verify.py.
    return dict(one_in=one_in, days=days, tests_for_half=trials, t4_years=trials*days/365)


def mersenne():
    ranked = read(BROAD/"ranking.json")
    current = read(BROAD/"cuda/summary.json")
    old_ms = read(QUARTETS/"bounded-comparison.json")["t4_mersenne_ms"]
    old = ranked["current"]
    new = ranked["leaders"][0]
    check(old["p"] == 332268407 and new["p"] == current["trials"][0]["exponent"] == 337223773,
          "other Mersenne candidates")
    prior = half(old["odds_denominator"], old["p"]*old_ms/86400000)
    now = half(new["odds_denominator"], current["days"])
    check(now["tests_for_half"] == current["equal_odds_tests_for_half"]
          and isclose(now["t4_years"], current["one_year_multiplier"]), "different odds")
    rough = new["p"]*(1-new["pm1_rejection"])/(exp(GAMMA)*new["bits"])
    return dict(prior=prior, current=now, current_rough=half(rough,current["days"]))


def comparison(prefix, timing, cost):
    previous = read(QUARTETS/"odds/next/comparison.json")
    prior = previous["timing"]
    screening = previous["screening"]
    check(previous["tf_bits"] == 61 and previous["candidate"]["L"] == 1<<22, "different screen")
    predicted = (prior["mixed_ms"]*prefix["mixed"] + prior["plain_ms"]*prefix["plain"])/86400000
    full = timing["full_days"]
    mixed = timing["mixed_ms"]
    extra = (screening["stage_one_steps"] + screening["after_first"]*
             screening["stage_two_operations"]*screening["product_equivalent"])
    staged = extra*mixed/86400000 + screening["after_both"]*full
    one_in = (1<<22)*log2(prefix["B"])/(exp(GAMMA)*61)
    reference = mersenne()
    baseline = reference["current_rough"]
    ratio = staged*one_in/(baseline["days"]*baseline["one_in"])
    return dict(old_days=prior["full_days"], prior_prediction_days=predicted,
                old_staged_days=previous["staged"]["days_per_tf_survivor"],
                projected_units=full*24*cost["rate"], available_days=cost["balance"]/cost["rate"]/24,
                change_from_previous=full/prior["full_days"]-1, tf_only=half(one_in, full),
                modeled_staged=half(one_in, staged), mersenne=reference,
                staged_work_per_prime_vs_current_rough=ratio)


def verify():
    files, cases, schedules = checked_bundle()
    text, report, cost = session(files)
    screen = verify_bands(text.splitlines(), {c["rank"]:c for c in cases})
    audited = samples.check(text)
    screen["powers"] = sum(c["powers"] for c in screen["candidates"])
    screen["checked"] = sum(c["checked"] for c in screen["candidates"])
    check(screen["checked"] == audited["sampled_powers"] and
          sum("factor" in c for c in screen["candidates"]) == audited["verified_divisors"],
          "trial audit disagreement")
    result = dict(screen=screen, audit=audited, usage=cost)
    check(screen["survivor"] is not None, "no survivor to time")
    prefix = schedules[str(screen["survivor"])]
    proof = report["proof"]
    names = read(QUARTETS/"cuda-next/report.json")["source"]
    check(proof["source"] == {name:report["sources"][name] for name in names}, "wrong proof build")
    log_lines = proof["log"].splitlines()
    expected = " ".join(["SCHEDULE", str(prefix["d"]), prefix["first"], *prefix["prefix"]])
    check(log_lines[0] == expected, "incorrect proof schedule")
    times = proof_timings(log_lines, prefix, ("paired","compact3","compact2"))
    for values in times.values():
        values["relative_to_paired"] = values["full_days"]/times["paired"]["full_days"]
        values["days_at_medians"] = (prefix["mixed"]*values["mixed_median_ms"] +
                                     prefix["plain"]*values["plain_median_ms"])/86400000
    best = min(times, key=lambda name:times[name]["full_days"])
    result.update(modes=times, best=best, estimate=comparison(prefix, times[best], cost))
    return result


if __name__ == "__main__":
    check(sys.argv[1:] in ([],["--record"]), "usage: verify.py [--record]")
    summary = verify()
    path = HERE/"summary.json"
    if sys.argv[1:]:
        with path.open("x") as output:
            json.dump(summary, output, indent=2, allow_nan=False)
            output.write("\n")
    check(summary == read(path), "result differs")
    print(summary["screen"]["survivor"], summary["best"], summary["usage"])
    print(summary["modes"])
    print(summary["estimate"])
