"""Reconcile bounded PrimeNet proof reports, then test cofactor lifts using high bits."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
from math import gcd, isqrt, lcm, prod
from pathlib import Path
import re
from urllib.request import urlopen

from cofactor_screen import PRIMENET, WORD, decimal_digits, get_factors, power_summary, require, signature


# The all-exponents proof request stops at 500 ordinary PRP exponents.
# Pick boundaries from the independent PRP CSV so each response stays smaller.
CUTS = (332192807, 332234827, 332297131, 332397953, 333069017,
        335019917, 404000341, 1999999974)
FULL = re.compile(r"[0-9a-fA-F]{16}")


def read_report(folder, name, path, fetch, sources):
    file = folder / (name + ".gz")
    url = PRIMENET + path
    if fetch and not file.exists():
        with urlopen(url, timeout=25) as response:
            raw = response.read(4_000_001)
        require(len(raw) < 4_000_001, "oversized PrimeNet report")
        if name.endswith(".json"):
            json.loads(raw)
        else:
            require(b"Exponent," in raw, "missing CSV")
        with file.open("xb") as output:
            output.write(gzip.compress(raw, mtime=0))
    raw = gzip.decompress(file.read_bytes())
    sources[name] = dict(url=url, sha256=hashlib.sha256(raw).hexdigest())
    return raw


def results(data):
    lines = iter(data.decode().splitlines())
    for title in lines:
        if not title:
            continue
        count = int(title.split()[0])
        columns = next(lines).split(",")
        for _ in range(count):
            row = dict(zip(columns, next(csv.reader([next(lines)])), strict=True))
            yield (int(row["Exponent"]), row["Residue"].upper(), row["ResidueType"],
                   row["ResidueBase"], row["Shift count"])


def carry(p, type3, type5):
    # A = 3^(M-1) mod M.  9A = B + hM, B = 3^(M+1) mod M.
    # The low word suffices to recover h since gcd(2^64, M) = 1.
    modulus = (pow(2, p, WORD) - 1) % WORD
    h = ((9*type5-type3) * pow(modulus, -1, WORD)) % WORD
    require(h < 9, f"impossible carry at M{p}")
    return h


def identity(p, row):
    return (p, row["prp_PRP_result64"].upper(), row["prp_PRP_result64_type"],
            row["prp_prp_base"], row["prp_shift_count"])


def archive(folder, fetch):
    sources = {}
    expected, seen = Counter(), Counter()
    for kind in ("prp", "prpcf"):
        path = f"/report_{kind}/?exp_lo={CUTS[0]}&exp_hi={CUTS[-1]-1}&txt=2"
        expected.update(results(read_report(folder, kind+".csv", path, fetch, sources)))
    projected = {}
    certified = set()
    pages = []
    states = Counter()
    for lo, stop in zip(CUTS, CUTS[1:]):
        path = f"/report_proof/?exp_lo={lo}&exp_hi={stop-1}&f=j"
        doc = json.loads(read_report(folder, f"proof-{lo}.json", path, fetch, sources))
        page = doc["results"]
        require(doc["numresults"] == len(page) < 500, "page could be truncated")
        pages.append(dict(lo=lo, hi=stop-1, exponents=len(page), timestamp=doc["timestamp"]))
        for key, entry in page.items():
            p = int(key)
            require(lo <= p < stop, "result outside requested range")
            for row in entry["prp"]:
                states["submissions"] += 1
                # A single proof parent can combine two tests at the same time.
                # The individual certificate entries retain their original shifts.
                report = identity(p, row)
                require(report in expected, f"missing PRP report at M{p}")
                seen[report] += 1
                for cert in row["certs"]:
                    states["certificates"] += 1
                    test = identity(p, cert)
                    require(test[:4] == report[:4] and test in expected, f"certificate mismatch at M{p}")
                    if test != report:
                        seen[test] += 1
                        states["merged_shifts"] += 1
                    require(int(cert["exponent"]) == p and cert["proof_prp"] in ("0", None),
                            f"unexpected proof result at M{p}")
                    a, b = cert["proof_type5_res64"], cert["proof_type3_res64"]
                    if not (FULL.fullmatch(a or "") and FULL.fullmatch(b or "")):
                        states["partial_or_masked"] += 1
                        continue
                    require(test[3] == "3", "different PRP base")
                    if test[2] in ("1", "5"):
                        require(test[1] == a.upper(), "inconsistent type 5 word")
                    if test[2] == "3":
                        require(test[1] == b.upper(), "inconsistent type 3 word")
                    h = carry(p, int(b, 16), int(a, 16))
                    pair = (a.upper(), b.upper(), h)
                    require(projected.setdefault(p, pair) == pair, f"conflicting pair at M{p}")
                    states["complete_pairs"] += 1
                    if (cert.get("proof_result_state") == "3" and cert.get("cert_result_state") == "1"
                            and cert.get("proof_sha3_hash")
                            and cert["proof_sha3_hash"] == cert.get("cert_sha3_hash")):
                        certified.add(p)
                        states["certified_pairs"] += 1
    require(certified == projected.keys(), "a pair lacks matching certification")
    require(expected == seen, f"CSV mismatch {list((expected-seen).items())[:3]} {list((seen-expected).items())[:3]}")
    exponents = {row[0] for row in expected}
    require(sum(page["exponents"] for page in pages) == len(exponents), "coverage gap")
    return dict(sources=sources, pages=pages, counts=dict(states), csv_rows=expected.total(),
                exponents=len(exponents), paired_exponents=len(projected),
                carries=Counter(r[2] for r in projected.values())), projected


def correction(p, factors):
    # M=fC, A=3^(M-1) mod M, S=3^(f-1) mod M. For C prime, A=S+jC.
    # Compute j (mod f) without materializing M, C, A or S.
    f = prod(factors)
    cmod, rem = divmod((pow(2, p, f*f) - 1) % (f*f), f)
    require(f > 1 and not rem and gcd(cmod, f) == 1, "invalid factorization")
    period = lcm(*(q-1 for q in factors))
    require(pow(3, period, f) == 1, "bad period")
    a = pow(3, (pow(2, p, period)-2) % period, f)
    return (a-pow(3, f-1, f))*pow(cmod, -1, f) % f


def compatible(f, j0, h, prefix, scale):
    # Intersect [prefix/scale,(prefix+1)/scale) with each allowed S/M
    # interval [h/9-j/f,(h+1)/9-j/f), using exact integer endpoints.
    return [j for j in (j0, j0-f) if -f < j < f
            and 9*prefix*f < ((h+1)*f-9*j)*scale
            and 9*(prefix+1)*f > (h*f-9*j)*scale]


def first_rejection(f, j0, h, quotient):
    # floor(S/C) is recorded by the earlier full GPU worker. Certify that
    # the entire bin agrees on a prefix before using that prefix.
    for bits in range(1, 65):
        scale = 1 << bits
        prefix = scale*quotient // f
        if prefix != (scale*(quotient+1)-1)//f:
            return None
        if not compatible(f, j0, h, prefix, scale):
            return dict(bits=bits, prefix=prefix)
    return None


def controls():
    # Check every prefix against the true lift. Also exercise the short
    # correction whenever f-1 is a verified period modulo f.
    counts = Counter()
    for p in (11, 23, 29, 37, 41, 43, 47, 53, 59, 67, 71, 73, 79, 83, 89, 97, 101, 109):
        m = (1 << p) - 1
        a = pow(3, m-1, m)
        h = carry(p, pow(3, m+1, m) % WORD, a % WORD)
        require(h == 9*a//m, "wrong high bucket")
        for c in range(2*p+1, min(m, 100000), 2*p):
            if m % c or any(c % d == 0 for d in range(2, isqrt(c)+1)):
                continue
            f = m//c
            # Direct A and S give the exact lift even for composite f.
            s = pow(3, f-1, m)
            j, rem = divmod(a-s, c)
            require(rem == 0, "prime cofactor identity failed")
            if pow(3, f-1, f) == 1:
                require(correction(p, [f]) == j % f, "wrong lift")
                counts["period_checks"] += 1
            require(j in compatible(f, j % f, h, 0, 1), "rejected unconditioned lift")
            for bits in range(1, min(p, 65)):
                prefix = s >> (p-bits)
                require(prefix == (s << bits)//m and j in compatible(f, j%f, h, prefix, 1 << bits),
                        "rejected prime control")
                counts["prefixes"] += 1
            require(first_rejection(f, j%f, h, s//c) is None, "incorrect high rejection")
            counts["positive"] += 1
    require(counts["positive"] and counts["period_checks"], "controls missing")
    return dict(counts)


def screen(root, projections):
    prior = json.loads((root/"summary.json").read_bytes())
    tested = {row["p"]: row for row in prior["results"]}
    old = json.loads((root/"coverage.json").read_bytes())
    require(set(projections).isdisjoint(old["remaining_ll"]), "additional LL evidence")
    rows = []
    for p, (a, b, h) in sorted(projections.items()):
        where = root if (root/f"M{p}.csv").exists() else root/"reuse"
        if not (where/f"M{p}.csv").exists():
            continue
        _, factors = get_factors(where, p, False)
        f = prod(factors)
        digits = decimal_digits(p, f)
        if digits < 100_000_000:
            require(p in old["below_threshold"], "different size result")
            continue
        j0 = correction(p, factors)
        shifts = compatible(f, j0, h, 0, 1)
        cword = (pow(2, p, WORD)-1)*pow(f, -1, WORD) % WORD
        words = [f"{(int(a,16)-j*cword)%WORD:016X}" for j in shifts]
        row = dict(p=p, digits=digits, factors=factors, type5=a, type3=b, h=h,
                   j_mod_f=j0, possible_short_words=words)
        if p in tested:
            low, quotient, _, digest = power_summary(root, p, f, f-1, 1, False)
            test, = [r for r in tested[p]["tests"] if r["kind"] == 1]
            require(test["log_sha256"] == digest and a in test["published"], "wrong power reference")
            high = first_rejection(f, j0, h, quotient)
            exact_bucket = compatible(f, j0, h, quotient, f)
            t = (quotient+j0) % f
            require(bool(exact_bucket) == (9*t//f <= h <= (9*(t+1)-1)//f)
                    and not (high and exact_bucket), "carry calculation disagrees")
            require(signature(p, factors, 1, low, quotient) != int(a,16)
                    and f"{low:016X}" not in words, "potential prime match")
            row.update(high_rejection=high, low_rejection=True, reference=digest)
        else:
            require(p in old["extra_verified_cf"], "unexpected factored exponent")
        rows.append(row)
    by_width = Counter(r["high_rejection"]["bits"] for r in rows if r.get("high_rejection"))
    return dict(cases=rows, high_rejections=by_width.total(), first_rejection_bits=by_width,
                low_rejections=sum(r.get("low_rejection", False) for r in rows),
                unique_lifts=sum(len(r["possible_short_words"]) == 1 for r in rows))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    folder = args.archive / "projections"
    if args.fetch:
        folder.mkdir(exist_ok=True)
    info, projections = archive(folder, args.fetch)
    info["controls"] = controls()
    info["screen"] = screen(args.archive, projections)
    print(json.dumps(info, indent=2))
