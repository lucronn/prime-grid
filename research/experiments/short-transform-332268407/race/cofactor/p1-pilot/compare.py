"""Estimate the time for 50% discovery at measured T4 rates, before proof."""
import json
from math import expm1, ceil, log, log1p, isclose
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
RACE = HERE.parents[1]
DAY = 86400
YEAR = 365*DAY


def read(path):
    return json.loads(path.read_bytes())


def estimate(candidate, seconds):
    prob = 1 / candidate["odds_denominator"]
    half = ceil(log(0.5) / log1p(-prob))
    full = candidate["p"] * seconds
    return dict(p=candidate["p"], odds_denominator=1/prob, tests_for_half=half,
                test_days=full/DAY, t4_years_for_half=half*full/YEAR,
                full_tests_per_year=int(YEAR/full),
                discovery_probability_per_year=-expm1(int(YEAR/full)*log1p(-prob)))


def compare():
    previous = read(RACE/"cuda-tune/report.json")["trials"][0]
    timing = read(RACE/"broad-screen/cuda/summary.json")
    ranking = read(RACE/"broad-screen/ranking.json")
    if previous["mode"] != "baseline" or previous["plan"] != timing["fastest"]:
        raise ValueError("different T4 plans")
    samples = re.findall(r"^SECONDS (\d+) ([\d.]+)$",previous["log"],re.MULTILINE)
    if [int(end) for end,s in samples] != [17527,19575]:
        raise ValueError("wrong baseline segments")
    old = estimate(ranking["current"],sum(float(s) for end,s in samples)/4096)
    leader = ranking["leaders"][0]
    speed = {r["exponent"]:r["checked_ms"]/1000 for r in timing["trials"]
             if r["plan"] == timing["fastest"]}
    now = estimate(leader,speed[leader["p"]])
    repeat = estimate(ranking["current"],speed[old["p"]])
    if not isclose(now["t4_years_for_half"],timing["one_year_multiplier"]):
        raise ValueError("inconsistent estimate")
    return dict(previous=old, previous_in_second_session=repeat, current=now,
                time_saved_vs_previous=1-now["t4_years_for_half"]/old["t4_years_for_half"],
                time_saved_within_session=1-now["t4_years_for_half"]/repeat["t4_years_for_half"])


if __name__ == "__main__":
    print(json.dumps(compare(),indent=2))
