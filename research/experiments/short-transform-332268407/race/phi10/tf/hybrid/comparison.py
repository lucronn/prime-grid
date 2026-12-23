"""Use the measured 64-bit sieve and the same P-1 schedule for each kernel."""
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from hybrid import run as tune
from trial import require
sys.path.insert(0, str(HERE.parent/"unsigned"))
import estimate


def compare():
    screen = estimate.evaluate()
    require(screen == estimate.read("estimate.json"), "wrong screen")
    data = tune.validate.evaluate(HERE, tune.bundle, tune.parse)
    require(data == tune.load("summary.json"), "wrong trial")
    old = tune.load("../../cuda/summary.json")
    previous = old["methods"][old["fastest"]]
    odds = screen["direct"]["one_in"]
    extra = screen["total_seconds"]/86400
    target = screen["reference"]["days"] * screen["reference"]["one_in"] / odds
    keep = 1-screen["screen"]["rejection"]
    # Recover the screen cost in mixed-step equivalents from the old projection.
    cost = (screen["screen"]["days"] - keep*previous["arithmetic_days"])/previous["mixed_ms"]
    require(0 < cost < 0.2, "incorrect P-1 reconstruction")
    baseline = data["modes"]["compressed2"]
    modes = {}
    for i,name in enumerate(tune.NAMES):
        sample = data["modes"][name]
        full = sample["arithmetic_days"]
        staged = full*keep + cost*sample["mixed_ms"]
        comparison = []
        for j in range(6):
            x,y = data["mixed"][j], data["plain"][j]
            def duration(mode):
                return x[mode]*tune.PLAN["mixed_prefix"] + y[mode]*tune.PLAN["plain_suffix"]
            comparison.append(duration(i)/duration(0))
        modes[name] = dict(
            ms=sample["weighted_ms"], median_ms=sample["median_ms"],
            paired_ratio=sample["weighted_ms"]/baseline["weighted_ms"],
            paired_range=[min(comparison),max(comparison)],
            vs_previous=sample["weighted_ms"]/previous["weighted_ms"],
            faster_blocks=sample["faster_blocks"], direct=estimate.projection(odds,full+extra),
            direct_ratio=(full+extra)/target, direct_margin_hours=(target-full-extra)*24,
            hypothetical_pm1=estimate.projection(odds,staged+extra),
            staged_ratio=(staged+extra)/target,
            staged_with_5pct_overhead=(1.05*staged+extra)/target)
    return dict(fastest=data["fastest"], modes=modes,
                reference=screen["reference"], break_even_ms=screen["required_ms_per_step"],
                units=data["estimated_units"]+screen["estimated_units"])


if __name__ == "__main__":
    require(sys.argv[1:] in ([],["--record"]),"usage: comparison.py [--record]")
    result = compare()
    if sys.argv[1:]:
        with (HERE/"comparison.json").open("x") as out:
            json.dump(result,out,indent=2,allow_nan=False)
            out.write("\n")
    require(result==tune.load("comparison.json"),"comparison changed")
    print(result["fastest"],result["break_even_ms"],result["units"])
    for name,row in result["modes"].items():
        print(name, *(round(row[key],5) for key in ("ms","median_ms","paired_ratio",
              "direct_ratio","staged_ratio","staged_with_5pct_overhead")), row["faster_blocks"])
