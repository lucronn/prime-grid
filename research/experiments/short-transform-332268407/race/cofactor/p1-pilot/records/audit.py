"""Replay the single-exponent public record check used for the P-1 pilot."""
import csv
import gzip
from hashlib import sha256
import html
import json
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
P = 340120457
WORD = "A334B08DDE7A8CAA"
RANGE = f"exp_lo={P}&exp_hi={P}"
URLS = {
    "effort.json": f"report_exponent_simple/?{RANGE}&faclim=1&json=1",
    "prp.csv": f"report_prp/?{RANGE}&txt=2",
    "factors.html": f"report_factors/?{RANGE}&txt=1&dispdate=1",
    "history.html": f"M{P}",
}


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def records():
    sources = json.loads((HERE/"sources.json").read_bytes())
    require(sources.keys() == URLS.keys(), "incomplete sources")
    pages = {}
    for name, path in URLS.items():
        raw = gzip.decompress((HERE/(name + ".gz")).read_bytes())
        entry = sources[name]
        require(entry["source"] == "https://www.mersenne.org/" + path and
                entry["sha256"] == sha256(raw).hexdigest(), "changed source " + name)
        pages[name] = raw.decode()
    effort = json.loads(pages["effort.json"])
    require(effort["result_count"] == 1, "unexpected effort report")
    info, = effort["results"]
    require(info == dict(exponent=P, no_factor_to_bits=76, Pm1_bound1=None,
                         Pm1_bound2=None), "factoring effort changed")

    title, *rows = pages["prp.csv"].splitlines()
    test, = csv.DictReader(rows)
    require(title == "1 Verified PRP test results" and test["Exponent"] == str(P)
            and test["Residue"] == WORD and not test["Error code"], "changed PRP")
    shift, kind, base = (int(test[k]) for k in ("Shift count","ResidueType","ResidueBase"))
    require((shift,kind,base) == (0,1,3), "unsupported archived residue")

    factors = pages["factors.html"].split("</nav>")[-1]
    require("PrimeNet Known Factors" in factors and
            all(f'name="exp_{field}" value="{P}"' in factors for field in ("lo","hi"))
            and 'name="txt" value="1" checked' in factors
            and "<pre" not in factors
            and re.match(r"\s*</article>\s*</section>",factors.split("</form>",1)[1]),
            "check returned factors")
    history = pages["history.html"].split("</nav>")[-1]
    body = " ".join(html.unescape(re.sub("<[^>]+>", " ", history)).split())
    require(f'{P:,}'.replace(","," ") + " Composite: proven not-prime with PRP test" in body
            and "Verified Certified Good" in body and WORD+" 0 1 3 History" in body,
            "status differs from PRP")
    require("No factors below 2 76" in body and "PM1" not in body and "P-1" not in body,
            "new P-1 effort or TF change")
    bands = re.findall(r"NF no factor TF: (\d+)-(\d+)",body)
    require([(int(a),int(b)) for a,b in bands] == [(a,a+1) for a in range(75,63,-1)],
            "trial factor history changed")

    seed = json.loads((HERE.parents[1]/"wide/b75/seed.json").read_bytes())
    require((seed["p"],seed["base"],seed["prp_word"]) == (P,base,WORD),
            "prefix reference belongs to another input")
    dates = [src["utc"] for src in sources.values()]
    return dict(p=P, tf=76, public_pm1_bounds=[info["Pm1_bound1"],info["Pm1_bound2"]],
                reported_factors=[], classification="composite", prp="verified certified good",
                word=WORD, shift=shift, residue_type=kind, base=base, software=test["Software"],
                date_found=test["Date found"], retrieved_utc=[min(dates),max(dates)],
                source_manifest_sha256=sha256((HERE/"sources.json").read_bytes()).hexdigest())


if __name__ == "__main__":
    require(sys.argv[1:] in ([],["--record"]), "usage: audit.py [--record]")
    data = records()
    record = HERE/"audit.json"
    if sys.argv[1:]:
        with record.open("x") as out:
            json.dump(data,out,indent=2)
            out.write("\n")
    require(data == json.loads(record.read_bytes()), "changed evidence")
    print(data)
