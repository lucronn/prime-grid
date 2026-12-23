"""Compare the December 20 GIMPS test exports against the unassigned search."""

import json
from hashlib import sha256
from pathlib import Path

import numpy as np
from flint import fmpz

from grid_census import FILES, read, records, restore, snapshot, verified_tests
from grid_inspector_effort import candidates

RECEIPTS = json.loads(Path(__file__).with_suffix(".json").read_bytes())
NEW = {332237557, 332417549, 333069361, 335023397, 661257787}
PROMOTED = 787232917


def reports():
    previous, _ = restore()
    old, current = {}, {}
    for key in ("all-prp.csv.gz", "all-ll.csv.gz", "all-prpcf.csv.gz"):
        change = RECEIPTS[key]
        assert change["url"] == FILES[key]["url"]
        base = previous[key]
        if sha256(base).hexdigest() != FILES[key]["sha256"]:
            base = read(key)
        old[key] = base
        lines = base.decode().splitlines(keepends=True)
        for start, end, rows in reversed(change["patch"]):
            lines[start:end] = rows
        raw = "".join(lines).encode()
        assert (
            len(raw) == change["bytes"] and sha256(raw).hexdigest() == change["sha256"]
        )
        current[key] = raw
        if key != "all-prp.csv.gz":
            assert base == raw
    return old, current


def certificate(p, rows, verified):
    receipt = RECEIPTS[f"proof{p}"]
    assert (
        receipt["url"]
        == f"https://www.mersenne.org/report_proof/?exp_lo={p}&exp_hi={p}&f=j"
    )
    c = receipt["cert"]
    assert c["exponent"] == str(p) and c["num_known_factors"] == "0"
    assert fmpz(p).is_prime()
    a = c["prp_PRP_result64"]
    assert c["prp_PRP_result64_type"] == "1" and c["prp_prp_base"] == "3"
    assert c["prp_error_code"].strip() in ("", "00000000")
    ((section, row),) = [(s, r) for s, r in rows if int(r[0]) == p]
    assert row[3:7] == (a, c["prp_shift_count"], "1", "3") and not row[7]
    assert len(a) == 16 and int(a[:14], 16) != 0
    b = c["proof_type3_res64"]
    if (p, 1) in verified:
        assert section == "Verified PRP test results" and verified[p, 1] == a
        assert c["prp_result_state"] == "1" and c["proof_result_state"] == "3"
        assert (
            c["cert_result_state"] == "1"
            and c["cert_sha3_hash"] == c["proof_sha3_hash"]
        )
        assert (
            c["cert_sha3_hash"]
            and c["proof_prp"] == "0"
            and c["proof_type5_res64"] == a
        )
        carry = (int(b, 16) - 9 * int(a, 16)) % 2**64
        assert carry <= 8
        print("Verified", p, a, b, carry)
        return
    assert section == "Unverified-Reliable PRP test results"
    assert c["prp_result_state"] == "5" and c["cert_result_state"] is None
    assert a.endswith("__")
    if p == 333069361:
        assert b is None and c["proof_result_state"] is None
        print("Provisional, PRP only", p, a)
        return
    assert c["proof_result_state"] == "2" and c["proof_prp"] == "0"
    assert c["proof_type5_res64"] == a and b.endswith("__")
    x, y = (int(s[:14], 16) << 8 for s in (a, b))
    possible = sum(
        any((9 * (x + i) + k - y) % 2**64 < 256 for k in range(9)) for i in range(256)
    )
    assert possible in (29, 30)
    print("Provisional, compatible final bytes", p, a, b, possible)


def parents(reports):
    return set.union(*(set(snapshot.lines(raw)) for raw in reports.values()))


def main():
    old, current = reports()
    original = parents(old)
    tested = parents(current)
    assert len(original) == 3536 and tested == original | NEW and len(tested) == 3541
    prp = current["all-prp.csv.gz"]
    rows = records(prp)
    assert sum(s == "Verified PRP test results" for s, row in rows) == 2282
    prior = verified_tests(old["all-prp.csv.gz"])
    verified = verified_tests(prp)
    assert prior.items() <= verified.items() and len(verified) == 2099
    assert verified.keys() - prior.keys() == {(332237557, 1), (PROMOTED, 1)}
    for p in sorted(NEW | {PROMOTED}):
        certificate(p, rows, verified)
    labels, _, _ = candidates()
    assert sha256(labels.astype("<u4").tobytes()).hexdigest() == (
        "0f68d893a65f7b933541a3813b79eddeae8cccf50ed7b0d2b8dac13496b104cc"
    )
    overlap = np.intersect1d(labels, list(tested), assume_unique=True)
    assert len(overlap) == 0
    print("Distinct tested, pool, overlap", len(tested), len(labels), len(overlap))


if __name__ == "__main__":
    main()
