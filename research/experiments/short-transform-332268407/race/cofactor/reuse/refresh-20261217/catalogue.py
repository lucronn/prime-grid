"""Reconstruct six PrimeNet reports using the previous snapshot and two rows."""

import csv
import gzip
from hashlib import sha256
from io import StringIO
import json
from math import isqrt
from pathlib import Path
import re
import sys


HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent/"refresh-20261216b"
ARCHIVE = HERE.parents[1]
sys.path.insert(0, str(PRIOR))
sys.path.insert(0, str(HERE.parent))
from compare import records
import capacity
from capacity import require, snapshot


NEW = 404_001_473


def verified_tests(raw):
    words = {}
    for (section, row), _ in records(raw).items():
        if section != "Verified PRP test results":
            continue
        exponent, word, kind, base, error = int(row[0]), row[3], row[5], row[6], row[7]
        if base != "3" or kind not in {"1", "4"} or error not in {"", "00000000"}:
            continue
        if not re.fullmatch(r"[0-9A-F]{16}", word):
            continue
        key = (exponent, int(kind))
        require(words.setdefault(key, word) == word, "conflicting verified words")
    return words


def insert(raw, receipt, prp):
    single = receipt["csv"].encode()
    require(sha256(single).hexdigest() == receipt["sha256"], "changed single-exponent CSV")
    patch = single.splitlines(keepends=True)
    lines = raw.splitlines(keepends=True)
    if prp:
        label = b" Verified PRP test results\n"
        require(patch[0] == b"1"+label and lines[0].endswith(label), "unexpected section")
        count = int(lines[0].split()[0])
        lines[0] = str(count+1).encode()+label
        start, stop = 2, count+2
    else:
        start, stop = 1, len(lines)
    require(len(patch) == start+1 and patch[-2] == lines[start-1], "wrong row layout")
    require(int(patch[-1].split(b",")[0]) == NEW, "unexpected exponent")
    position = next(i for i in range(start, stop) if int(lines[i].split(b",")[0]) > NEW)
    lines.insert(position, patch[-1])
    return b"".join(lines)


def reports(evidence):
    parent = PRIOR/"delta.json"
    require((HERE/evidence["baseline"]).resolve() == parent, "unexpected baseline")
    require(sha256(parent.read_bytes()).hexdigest() == evidence["baseline_sha256"],
            "baseline changed")
    old = json.loads(parent.read_bytes())["reports"]
    require(old.keys() == evidence["reports"].keys(), "incomplete record set")
    changed = {"all-prp.csv.gz": "prp", "tf-prp.csv.gz": "effort"}
    current = {}
    for name, receipt in evidence["reports"].items():
        raw = gzip.decompress((PRIOR/name).read_bytes())
        require(receipt["url"] == old[name]["url"], "report query changed")
        require(sha256(raw).hexdigest() == old[name]["sha256"], "changed prior report")
        if name in changed:
            raw = insert(raw, evidence[changed[name]], name == "all-prp.csv.gz")
        require(sha256(raw).hexdigest() == receipt["sha256"], "full report hash mismatch")
        current[name] = raw
    return current


def check_proof(evidence, words, effort):
    cert = evidence["proof"]["certificate"]
    require(cert["exponent"] == str(NEW) and cert["num_known_factors"] == "0",
            "different proof or factor count")
    require(cert["proof_power"] == "11" and cert["proof_result_state"] == "3"
            and cert["cert_result_state"] == "1" and cert["prp_result_state"] == "1"
            and cert["cert_sha3_hash"] == cert["proof_sha3_hash"], "certificate status")
    require(cert["prp_PRP_result64_type"] == "1" and cert["prp_prp_base"] == "3"
            and cert["prp_error_code"] == "00000000", "unsuitable PRP parameters")
    a = words[NEW, 1]
    b = cert["proof_type3_res64"]
    require(a == cert["prp_PRP_result64"] == cert["proof_type5_res64"] == "99601C777B6CDE97",
            "PRP and proof records disagree")
    quotient = (int(b, 16)-9*int(a, 16)) % (1 << 64)
    require(quotient == 4, "unexpected Mersenne reduction")
    require(effort[NEW][1:] == ["81", "4950000", "58200000", "20", "", "1xVerified"],
            "effort mismatch")
    require(all(NEW % d for d in range(2, isqrt(NEW)+1)), "nonprime exponent")
    return {"p": NEW, "type1": a, "type3": b, "quotient": quotient}


def recent(evidence, parents):
    raw = (HERE/"recent.csv").read_bytes()
    require(sha256(raw).hexdigest() == evidence["recent"]["csv_sha256"], "changed daily rows")
    seen = set()
    for row in csv.DictReader(StringIO(raw.decode())):
        p, q = int(row["Exponent"]), int(row["Factor"])
        require(332_192_807 <= p <= 999_999_937 and row["Date found"] in
                {"2026-12-16", "2026-12-17"}, "row outside the daily report")
        require((p, q) not in seen and q > 1 and (q-1) % (2*p) == 0 and pow(2, p, q) == 1,
                "invalid or duplicate factor")
        seen.add((p, q))
    require(len(seen) == 346 and not {p for p, _ in seen} & parents, "daily factor overlap")
    return len(seen)


def catalogue():
    evidence = json.loads((HERE/"sparse.json").read_bytes())
    raw = reports(evidence)
    tests = {}
    factored = set()
    for kind in ("prp", "prpcf", "ll"):
        body = raw[f"all-{kind}.csv.gz"]
        tests[kind] = set(snapshot.lines(body))
        if kind != "prpcf":
            factored.update(snapshot.factor_status(body))
    parents = set.union(*tests.values())
    depths = {}
    for kind in ("prp", "ll"):
        effort = snapshot.lines(raw[f"tf-{kind}.csv.gz"])
        for p, row in effort.items():
            bits = int(row[1])
            require(p in tests[kind] and depths.setdefault(p, bits) == bits,
                    "inconsistent trial depth")
    trial = ARCHIVE/"wide/b75/audit.json"
    check = json.loads(trial.read_bytes())
    require(check["p"] == 1_000_000_007 and check["upper"] == 1 << 75 and not check["hits"]
            and sha256(trial.with_name("result.json").read_bytes()).hexdigest()
            == check["result_sha256"], "trial archive changed")
    depths[check["p"]] = 75
    old_parents, old_prp, old_depths = capacity.parents()
    require(parents == old_parents | {NEW} and tests["prp"] == old_prp | {NEW},
            "unexpected parents")
    require(depths == {**old_depths, NEW: 81, check["p"]: 75}, "unexpected factoring delta")
    require(len(factored) == 51 and not factored & depths.keys(), "newly factored parent")
    words = verified_tests(raw["all-prp.csv.gz"])
    proof = check_proof(evidence, words, snapshot.lines(raw["tf-prp.csv.gz"]))
    usable = {p for p, _ in words} & depths.keys()
    groups = {"all": set(depths), "prp": tests["prp"] & depths.keys(), "verified": usable}
    stats = {"parents": len(parents), "known_factor_and_test": len(factored),
             "unfactored": {k: len(v) for k, v in groups.items()},
             "recent_factors_checked": recent(evidence, parents), "proof": proof}
    return stats, depths, groups


if __name__ == "__main__":
    print(json.dumps(catalogue()[0], indent=2))
