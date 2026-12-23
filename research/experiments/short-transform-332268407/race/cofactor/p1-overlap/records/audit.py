"""Replay the two PrimeNet checks and match their archived residues to both job lists."""
import csv
import gzip
from hashlib import sha256
import html
import json
from pathlib import Path
import re
import sys


HERE = Path(__file__).resolve().parent
EXPONENTS = (340124137, 340125937)


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def check_exponent(p):
    query = f"exp_lo={p}&exp_hi={p}"
    paths = {
        "effort.json": f"report_exponent_simple/?{query}&faclim=1&json=1",
        "prp.csv": f"report_prp/?{query}&txt=2",
        "factors.html": f"report_factors/?{query}&txt=1&dispdate=1",
        "history.html": f"M{p}",
    }
    directory = HERE / str(p)
    manifest = (directory / "sources.json").read_bytes()
    sources = json.loads(manifest)
    require(sources.keys() == paths.keys(), f"M{p} incomplete sources")
    pages = {}
    for name, path in paths.items():
        raw = gzip.decompress((directory / (name + ".gz")).read_bytes())
        entry = sources[name]
        require(entry["source"] == "https://www.mersenne.org/" + path and
                entry["sha256"] == sha256(raw).hexdigest(), f"M{p} changed source {name}")
        pages[name] = raw.decode()

    effort = json.loads(pages["effort.json"])
    require(effort["result_count"] == 1, f"M{p} unexpected effort report")
    info, = effort["results"]
    require(info == dict(exponent=p, no_factor_to_bits=76, Pm1_bound1=None,
                         Pm1_bound2=None), f"M{p} factoring effort changed")

    title, *rows = pages["prp.csv"].splitlines()
    test, = csv.DictReader(rows)
    word = test["Residue"]
    require(title == "1 Verified PRP test results" and test["Exponent"] == str(p)
            and re.fullmatch("[0-9A-F]{16}", word) and not test["Error code"],
            f"M{p} invalid PRP")
    shift, kind, base = (int(test[k]) for k in ("Shift count", "ResidueType", "ResidueBase"))
    require((shift, kind, base) == (0, 1, 3), f"M{p} unsupported archived residue")

    factors = pages["factors.html"].split("</nav>")[-1]
    require("PrimeNet Known Factors" in factors and
            all(f'name="exp_{field}" value="{p}"' in factors for field in ("lo", "hi"))
            and 'name="txt" value="1" checked' in factors and "<pre" not in factors
            and re.match(r"\s*</article>\s*</section>", factors.split("</form>", 1)[1]),
            f"M{p} check returned factors")
    history = pages["history.html"].split("</nav>")[-1]
    body = " ".join(html.unescape(re.sub("<[^>]+>", " ", history)).split())
    require(f"{p:,}".replace(",", " ") + " Composite: proven not-prime with PRP test" in body
            and "Verified Certified Good" in body and word + " 0 1 3 History" in body,
            f"M{p} status differs from PRP")
    require("No factors below 2 76" in body and "PM1" not in body and "P-1" not in body,
            f"M{p} new P-1 effort or TF change")
    bands = re.findall(r"NF no factor TF: (\d+)-(\d+)", body)
    require([(int(a), int(b)) for a, b in bands] == [(a, a+1) for a in range(75, 63, -1)],
            f"M{p} trial factor history changed")

    dates = [src["utc"] for src in sources.values()]
    return dict(p=p, tf=info["no_factor_to_bits"], word=word,
                public_pm1_bounds=[info["Pm1_bound1"], info["Pm1_bound2"]],
                reported_factors=[], classification="composite", prp="verified certified good",
                shift=shift, residue_type=kind, base=base, software=test["Software"],
                date_found=test["Date found"], retrieved_utc=[min(dates), max(dates)],
                source_manifest_sha256=sha256(manifest).hexdigest())


def records():
    checked = [check_exponent(p) for p in EXPONENTS]
    expected = [(item["p"], item["word"], item["tf"]) for item in checked]
    jobs_file = HERE.parents[1] / "wide/b75/opportunities.json"
    schedules = json.loads(jobs_file.read_bytes())["schedules"]
    require([(s["b1"], s["b2"]) for s in schedules] == [(7500, 60000), (15000, 180000)],
            "changed P-1 schedules")
    for schedule in schedules:
        jobs = [(j["p"], j["word"], j["tf"]) for j in schedule["jobs"] if j["p"] in EXPONENTS]
        require(jobs == expected, f"jobs differ from archived records for B1={schedule['b1']}")
    return checked


if __name__ == "__main__":
    require(sys.argv[1:] in ([], ["--record"]), "usage: audit.py [--record]")
    data = records()
    record = HERE / "audit.json"
    if sys.argv[1:]:
        with record.open("x") as out:
            json.dump(data, out, indent=2)
            out.write("\n")
    require(data == json.loads(record.read_bytes()), "changed evidence")
    print([(item["p"], item["word"], item["tf"]) for item in data])
