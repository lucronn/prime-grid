"""Compare the six saved public reports to the immediately preceding snapshot."""
from collections import Counter
import csv
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE.parents[1] / "wide/b73"))
import snapshot


def records(data):
    """Keep every test, including duplicate exponents and section membership."""
    lines = iter(data.decode().splitlines())
    result = Counter()
    for line in lines:
        if line.startswith("Exponent,"):
            result.update(("effort", tuple(row)) for row in csv.reader(lines))
            break
        count, section = line.split(" ", 1)
        header = next(lines).split(",")
        assert header[0] == "Exponent"
        for _ in range(int(count)):
            row = next(csv.reader([next(lines)]))
            assert len(row) == len(header) and row[0].isdigit()
            result[section, tuple(row)] += 1
    return result


def compare():
    baseline = snapshot.folder
    prior = json.loads((baseline / "delta.json").read_bytes())
    assert snapshot.inspect() == prior
    snapshot.folder = HERE
    reports = {}
    parents, factored = set(), set()
    changes = {}
    for name, source in prior["reports"].items():
        url = source["url"]
        old = gzip.decompress((baseline / name).read_bytes())
        assert sha256(old).hexdigest() == source["sha256"]
        new = snapshot.read(name, url, False)
        before, after = records(old), records(new)
        added, removed = after - before, before - after
        changes[name] = (removed, added)
        keys = set(snapshot.lines(new))
        earlier = set(snapshot.lines(old))
        factors = snapshot.factor_status(new)
        if name.startswith("all-"):
            parents.update(keys)
            factored.update(factors)
        reports[name] = dict(
            url=url, sha256=sha256(new).hexdigest(), byte_identical=old == new,
            records=sum(after.values()), exponents=len(keys),
            new=sorted(keys - earlier), removed=sorted(earlier - keys),
            newly_factored=sorted(factors - snapshot.factor_status(old)),
            changed=sorted({int(row[0]) for _, row in added + removed}),
        )

    # Account for the entire record-level delta, including each masked suffix.
    prp_old, prp_new = changes["all-prp.csv.gz"]
    tf_old, tf_new = changes["tf-prp.csv.gz"]
    updates = []
    for (section, row), count in sorted(prp_new.items()):
        assert section == "Verified PRP test results" and count == 1
        assert row[4:8] == ("0", "1", "3", "")
        p, word = int(row[0]), row[3]
        masked = word[:14] + "__"
        old_row = row[:3] + (masked,) + row[4:]
        assert prp_old.pop(("Unverified-Reliable PRP test results", old_row)) == 1
        effort, = [r for _, r in tf_new if r[0] == row[0]]
        assert effort[-1] == "1xVerified" and p not in factored
        assert tf_new.pop(("effort", effort)) == 1
        assert tf_old.pop(("effort", effort[:-1] + ("1xUnverified (Reliable)",))) == 1
        updates.append(dict(exponent=p, previous=masked, residue=word, base=3,
                            residue_type=1, tf=int(effort[1]), b1=int(effort[2]),
                            b2=int(effort[3]), factored=False))
    assert not prp_old and not tf_old and not tf_new
    for name in ("all-ll.csv.gz", "all-prpcf.csv.gz", "tf-ll.csv.gz"):
        assert reports[name]["byte_identical"]
    target = prior["parent"]
    raw = snapshot.read("effort.json.gz", target["url"], False)
    assert json.loads(raw) == target["report"]
    assert raw == gzip.decompress((baseline / "effort.json.gz").read_bytes())
    reports["effort.json.gz"] = dict(url=target["url"], sha256=sha256(raw).hexdigest(),
                                    byte_identical=True)
    candidates = set(reports["all-prpcf.csv.gz"]["changed"])
    for name in ("all-prp.csv.gz", "all-ll.csv.gz"):
        candidates.update(reports[name]["newly_factored"])
        candidates.update(factored.intersection(reports[name]["changed"]))
    return dict(baseline="../../wide/b73/snapshot/delta.json",
                fetched_utc=["2026-12-16T09:07:46Z", "2026-12-16T09:07:52Z"],
                distinct_parents=len(parents), factored_prp_or_ll_parents=len(factored),
                verified_prp_updates=updates, new_cofactor_inputs=sorted(candidates),
                reports=reports)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("run with assertions enabled: compare.py [--record]")
    result = compare()
    path = HERE / "delta.json"
    if sys.argv[1:]:
        with path.open("x") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    assert result == json.loads(path.read_bytes())
    print(result["distinct_parents"], result["factored_prp_or_ll_parents"])
    print(result["verified_prp_updates"])
