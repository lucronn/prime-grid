"""Replay the archived PrimeNet reports for the folded P-1 job."""
import importlib.util
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
P = 340127537


def record():
    # Give the existing single-exponent parser a private copy of its source root.
    parser_file = HERE.parents[1] / "records/audit.py"
    spec = importlib.util.spec_from_file_location("fold_evidence", parser_file)
    audit = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(audit)
    audit.HERE = HERE
    result = audit.check_exponent(P)
    expected = (P, "FC1F0891A823F932", 76)
    audit.require((result["p"], result["word"], result["tf"]) == expected,
                  "archived folded input changed")
    jobs_file = HERE.parents[2] / "wide/b75/opportunities.json"
    schedules = json.loads(jobs_file.read_bytes())["schedules"]
    audit.require(schedules, "missing schedules")
    for schedule in schedules:
        jobs = [(j["p"], j["word"], j["tf"]) for j in schedule["jobs"] if j["p"] == P]
        audit.require(jobs == [expected], "queued job differs from PrimeNet")
    return result


if __name__ == "__main__":
    item = record()
    if item != json.loads((HERE / "record.json").read_bytes()):
        raise ValueError("archived evidence changed")
    print(item)
