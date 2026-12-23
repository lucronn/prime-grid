"""Price the measured T4 factor work against direct and staged tests."""
import json
from math import isclose
import sys

import extend
from extend import HERE, read, require, validate
sys.path.insert(0, str(HERE.parents[1] / "cuda"))
from discovery import compare, projection


def evaluate():
    first = validate.evaluate()
    second = validate.evaluate(HERE, extend.bundle, extend.parse)
    require(first == validate.load("summary.json") and second == read("summary.json"),
            "phase results differ")
    require(first["leader"] == second["leader"] == 0 and
            first["bands"][-1]["hi"] == second["bands"][0]["lo"] and
            second["bands"][-1]["hi"] == validate.boundary(64), "incomplete sieve")
    models = compare([51, 62, 64, 67])
    known = json.loads((HERE.parents[1] / "cuda/discovery.json").read_bytes())
    for bits in ("51", "62", "67"):
        require(models["hypothetical_pm1"][bits] == known["hypothetical_pm1"][bits],
                "old comparison changed")
    reference = models["mersenne"]
    stages = models["hypothetical_pm1"]["64"]
    full = models["phi10"]["days"]
    one_in = stages["one_in"]
    target = reference["one_in"]*reference["days"]/one_in
    require(isclose(target*stages["direct_ratio"], full), "wrong denominator")
    # Charge both allocations, including the 26 other inputs in the shared
    # scan, to this single survivor. This is a scenario, not a population mean.
    units = first["estimated_units"]+second["estimated_units"]
    extra = units/1.32/24
    direct = projection(one_in, full+extra)
    filtered = projection(one_in, stages["days"]+extra)
    return dict(bits=64, leader=0, total_seconds=extra*86400, estimated_units=units,
                powers=first["powers"]+second["powers"], audited=first["audited"]+second["audited"],
                gpu_seconds=first["seconds"]+second["seconds"],
                leader_powers=first["candidates"][0]["powers"]+second["powers"],
                reference=reference, direct=direct, ratio_direct=direct["days"]/target,
                hypothetical_pm1=filtered, screen=stages, ratio_staged=filtered["days"]/target,
                extra_hours_allowed=(target-filtered["days"])*24,
                extra_fraction_allowed=(target-extra)/stages["days"]-1,
                ratio_2pct_overhead=(1.02*stages["days"]+extra)/target,
                ratio_5pct_overhead=(1.05*stages["days"]+extra)/target,
                required_ms_per_step=(target-extra)*86400000/332352450)


if __name__ == "__main__":
    require(sys.argv[1:] in ([], ["--record"]), "usage: estimate.py [--record]")
    result = evaluate()
    if sys.argv[1:]:
        with (HERE/"estimate.json").open("x") as out:
            json.dump(result,out,indent=2)
            out.write("\n")
    require(result==read("estimate.json"),"estimate differs")
    print(json.dumps(result,indent=2))
