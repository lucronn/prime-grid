"""Cross-check proof coverage against test, factor and trial-factoring reports.

Run python3 -B classify.py for the offline check. The local tf-prp.csv.gz
uses the URL in ../coverage.json, refreshed after the new PRP at 332235769.
"""
from collections import Counter
import csv
import gzip
from hashlib import sha256
import json
from math import gcd, prod
from pathlib import Path
import re
import sys


here = Path(__file__).resolve().parent
archive = here.parent
first, last = 332_192_807, 1_999_999_973
inputs = {}


def check(ok, message):
    if not ok:
        raise ValueError(message)


def read(path):
    raw = path.read_bytes()
    if path.suffix == ".gz":
        raw = gzip.decompress(raw)
    inputs[str(path.relative_to(archive))] = sha256(raw).hexdigest()
    return raw.decode()


def grouped_csv(path):
    lines = iter(read(path).splitlines())
    for line in lines:
        if not line:
            continue
        size, section = line.split(" ", 1)
        fields = next(lines).split(",")
        for row in csv.DictReader((next(lines) for _ in range(int(size))), fieldnames=fields):
            yield int(row["Exponent"]), section, row


def proof_sets(paths, tests):
    exponents, submitted, certified = set(), Counter(), set()
    full, good = Counter(), Counter()
    pairs = {}
    next_start = first
    rows = certificates = 0
    for path in paths:
        doc = json.loads(read(path))
        params = doc["params"]
        lo, hi = params["exp_lo"], params.get("exp_hi", last)
        check(lo == next_start and lo <= hi <= last, "gap or overlap in requested ranges")
        next_start = hi + 1
        check(doc["numresults"] == len(doc["results"]), "wrong page count")
        for key, group in doc["results"].items():
            p = int(key)
            check(lo <= p <= hi and p not in exponents and group["prp"], "invalid exponent")
            exponents.add(p)
            for row in group["prp"]:
                rows += 1
                submitted[signature(p, row)] += 1
                for cert in row["certs"]:
                    certificates += 1
                    check(int(cert["exponent"]) == p, "certificate under wrong exponent")
                    certified.add(signature(p, cert))
                    words = cert["proof_type3_res64"], cert["proof_type5_res64"]
                    if not all(re.fullmatch("[0-9A-F]{16}", w or "") for w in words):
                        continue
                    check(pairs.setdefault(p, words) == words, f"inconsistent words at {p}")
                    full[p] += 1
                    if (cert["proof_result_state"] == "3" and cert["cert_result_state"] == "1"
                            and cert.get("proof_sha3_hash")
                            and cert["proof_sha3_hash"] == cert.get("cert_sha3_hash")):
                        good[p] += 1
    check(next_start == last+1, "omitted tail of proof range")
    check(not (submitted - tests) and certified <= tests.keys(), "proof without matching CSV row")
    check(good.keys() == full.keys(), "a pair lacks a successful, matching certification")
    counts = dict(exponents=len(exponents), prp_groups=rows, cert_rows=certificates,
                  complete_rows=full.total(), certified_complete_rows=good.total(), complete=len(full))
    return exponents, submitted, certified, pairs, counts


def signature(p, record):
    return (p, record["prp_PRP_result64_type"], record["prp_prp_base"],
            record["prp_PRP_result64"], record["prp_shift_count"])


def effort(path):
    rows = list(csv.DictReader(read(path).splitlines()))
    data = {int(row["Exponent"]): row for row in rows}
    check(len(data) == len(rows) and all(0 < int(r["TF"]) <= 99 for r in rows), "invalid TF data")
    return data


def factors(p, folder):
    rows = list(csv.DictReader(read(folder / f"M{p}.csv").splitlines()))
    qs = [int(r["Factor"]) for r in rows]
    f = prod(qs)
    check(rows and all(int(r["Exponent"]) == p for r in rows), "factor file mismatch")
    check(all(q > 1 for q in qs) and f.bit_length() < p, "invalid factor range")
    check(pow(2, p, f) == 1 and gcd((pow(2, p, f*f)-1)//f, f) == 1, f"bad split at M{p}")
    return qs


def classify():
    historical = json.loads(read(archive/"coverage.json"))
    tests = Counter()
    prp, factored, direct = set(), set(), {}
    for name in ("prp", "prpcf"):
        for p, section, row in grouped_csv(here/f"{name}.csv.gz"):
            tests[p, row["ResidueType"], row["ResidueBase"], row["Residue"], row["Shift count"]] += 1
            if name == "prpcf":
                direct[p] = int(row["#Factors"])
            else:
                prp.add(p)
                if "Factored" in section:
                    factored.add(p)
    broad, _, _, old, earlier = proof_sets([archive/"proof.json.gz"], tests)
    all_p, submitted, certs, pairs, counts = proof_sets(sorted(here.glob("proof-*.json.gz")), tests)
    covered = set(pairs)
    original = {p for p, _, _ in grouped_csv(archive/"all-prp.csv.gz")}
    original.update(p for p, _, _ in grouped_csv(archive/"all-prpcf.csv.gz"))
    check(broad <= original <= all_p, "original test set is inconsistent")
    check(all_p == prp | direct.keys(), "test missing from proof ranges")
    check(broad <= all_p and old.items() <= pairs.items(), "old proof information lost")
    # PrimeNet groups the two simultaneous submissions at p=332730043.
    # Each original shift is still present in the parent group's certificates.
    missing = tests - submitted
    check(missing.total() == 1 and missing.keys() <= certs, "missing test identification")
    (merged, kind, base, word, shift), = missing
    check(merged == 332730043 and any(t[:4] == (merged,kind,base,word) and t[-1] != shift
                                   for t in submitted.keys() & certs), "wrong merged shifts")

    tf = effort(here/"tf-prp.csv.gz")
    prior = effort(archive/"tf-prp.csv.gz")
    check(prior.items() <= tf.items() and tf.keys()-prior.keys() == {332235769}, "TF refresh changed")
    ll = list(grouped_csv(archive/"all-ll.csv.gz"))
    ll_tested = {p for p, _, _ in ll}
    ll_known = {p for p, section, _ in ll if "Factored" in section}
    ll_tf = effort(archive/"tf-ll.csv.gz")
    check(ll_tf.keys() == ll_tested - ll_known, "LL trial coverage mismatch")
    check(all(tf[p] == ll_tf[p] for p in tf.keys() & ll_tf.keys()), "TF reports disagree")
    special, = json.loads(read(archive/"effort-1000000007.json"))["report"]["results"]
    check(special["exponent"] == 1000000007 and special["no_factor_to_bits"] == 67,
          "missing separate TF record")
    check(prp - factored == tf.keys() | {special["exponent"]}, "unclassified PRP status")
    known = factored | ll_known | direct.keys()
    check(known.isdisjoint(tf.keys() | ll_tf.keys()), "factor status conflict")
    for p in sorted(known):
        current = factors(p, archive) if p in factored | ll_known else None
        if p in direct:
            latest = factors(p, archive/"reuse")
            check(current is None or current == latest, "inconsistent direct factor list")
            check(len(latest) == direct[p], "additional factor since direct PRP-CF")

    summary = json.loads(read(archive/"summary.json"))
    below = {r["p"] for r in summary["below_threshold"]}
    screened = {r["p"] for r in summary["results"]}
    screened_ll = {r["p"] for r in summary["lucas_lehmer"]["results"]}
    unresolved = {r["p"] for r in summary["lucas_lehmer"]["outside_method"]}
    check(screened == factored - below and screened_ll == ll_known - unresolved,
          "prior screen sets disagree")
    check(unresolved == set(historical["remaining_ll"]), "unexpected LL set")
    classes = dict(prior_prp=screened, prior_ll=screened_ll, unresolved_ll=unresolved,
                   below_threshold=below, direct_only=direct.keys()-factored,
                   tf_no_reported_factor=set(tf), separate_tf={special["exponent"]})
    check(set.union(*classes.values()) == all_p | ll_known and
          sum(map(len, classes.values())) == len(all_p | ll_known), "gap or overlap in classification")
    for name in historical["sources"]:
        check(inputs[name] == historical["sources"][name]["sha256"], f"changed archive {name}")
    by_class = {}
    for name, members in classes.items():
        matched = members & covered
        by_class[name] = dict(in_proof_report=len(members & all_p), paired=len(matched),
                              added_pairs=len(matched-old.keys()))
        if members <= known:
            by_class[name]["paired_exponents"] = sorted(matched)
    no_bounds = {p for p,r in tf.items() if not r["P-1 B1"] and not r["P-1 B2"]}
    weakest = min(int(tf[p]["TF"]) for p in covered & no_bounds)
    return dict(tf_snapshot_url=historical["sources"]["tf-prp.csv.gz"]["url"],
                broad=earlier, split=counts, csv_rows=tests.total(), merged_exponent=merged,
                added_exponents=len(all_p-broad), added_complete=len(covered-old.keys()),
                prior_csv_missing_from_broad=len(original-broad), new_to_csv=sorted(all_p-original),
                classification=by_class, paired_with_prior_ll=len(covered & ll_tested),
                paired_with_known_factors=len(covered & known), paired_without_pm1=len(covered & no_bounds),
                lowest_tf_bits_without_pm1=weakest,
                lowest_tf_without_pm1=sorted(p for p in covered & no_bounds if int(tf[p]["TF"]) == weakest),
                paired_tf_bits=Counter(int(tf[p]["TF"]) for p in covered & tf.keys()),
                unclassified=sorted(covered-set.union(*classes.values())), uncompressed_sha256=inputs)


if __name__ == "__main__":
    check(sys.argv[1:] in ([], ["--record"]), "expected no arguments or --record")
    result = classify()
    serialized = json.dumps(result, indent=2, sort_keys=True) + "\n"
    path = here/"classify.json"
    if sys.argv[1:]:
        with path.open("x") as out:
            out.write(serialized)
    check(path.read_text() == serialized, "saved classification differs")
    print(json.dumps({k:v for k,v in result.items() if k != "uncompressed_sha256"}, indent=2))
