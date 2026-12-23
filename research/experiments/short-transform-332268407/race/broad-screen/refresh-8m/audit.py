"""Refresh public TF and P-1 effort, then rank at common checked-step cost.

Use --capture once to store the raw responses. --record generates the result
from those receipts. With no arguments this only replays the frozen inputs.
"""
from collections import Counter
import csv
from datetime import datetime, timezone
import gzip
from hashlib import sha256
import html
import json
from math import exp, isclose, isqrt, log10
from pathlib import Path
import re
import sys
import tempfile
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent
RAW = HERE / "receipts"
sys.path.insert(0, str(PARENT))
from rank import BASE, CURRENT, DATA, GAMMA, HIGH, MINIMUM, REPORT, STEPS, get_inputs, pm1_model, require
from rank_public_effort import exponent_sieve

STOP = 334_200_000
FAST = 332_237_359
IMPROVED = (FAST, 332_237_557, 332_237_713)
REFERENCE = 337_223_773
OTHER = 335_064_503
PREVIOUS = 333_992_471
CHECK = (*IMPROVED, REFERENCE, OTHER)


def urls():
    public = {
        "pm1.csv": REPORT.format(depth=1,pm1=1),
        "deep.csv": REPORT.format(depth=83,pm1=0),
        "short.csv": REPORT.format(depth=1,pm1=0).replace(f"exp_hi={HIGH}",f"exp_hi={STOP-1}"),
    }
    # The form permits upper depth 99. Request individual depths since a
    # range ending at 99 can be interpreted as only its lowest depth.
    for b in (88,96,97,98,99):
        public[f"tf{b}.csv"] = REPORT.format(depth=b,pm1=0).replace("bits_hi=95", f"bits_hi={b}")
    for p in CHECK:
        query = f"exp_lo={p}&exp_hi={p}"
        public[f"M{p}.html"] = BASE + f"M{p}"
        public[f"effort{p}.json"] = BASE + f"report_exponent_simple/?{query}&faclim=1&json=1"
        public[f"assignments{p}.json"] = BASE + f"assignments/?{query}&f=j"
    return public


def capture():
    require(not RAW.exists(),"receipts already exist")
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        folder = Path(tmp) / "receipts"
        folder.mkdir()
        manifest = {}
        for name,url in urls().items():
            with urlopen(url,timeout=20) as stream:
                data = stream.read(2_000_001)
                require(stream.status==200 and len(data)<=2_000_000,"bad response")
                manifest[name] = dict(url=url,http_date=stream.headers["Date"],
                                      received_utc=datetime.now(timezone.utc).isoformat(),
                                      size=len(data),sha256=sha256(data).hexdigest())
                (folder/(name+".gz")).write_bytes(gzip.compress(data,mtime=0))
        (folder/"manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")
        folder.rename(RAW)


def receipts():
    manifest = json.loads((RAW/"manifest.json").read_bytes())
    expected = urls()
    require(expected.keys()==manifest.keys(),"incomplete source set")
    data = {}
    for name,url in expected.items():
        raw = gzip.decompress((RAW/(name+".gz")).read_bytes())
        entry = manifest[name]
        require(entry["url"]==url and entry["size"]==len(raw)
                and entry["sha256"]==sha256(raw).hexdigest(),"mismatched source")
        data[name] = raw.decode()
    times = [m["received_utc"] for m in manifest.values()]
    return data, dict(first=min(times),last=max(times),count=len(times),
                      manifest_sha256=sha256((RAW/"manifest.json").read_bytes()).hexdigest())


def parse(text,high,low_bits,high_bits):
    rows = {}
    for r in csv.DictReader(text.splitlines()):
        p = int(r["Exponent"])
        bits = int(r["TF"])
        b1 = int(r["P-1 B1"] or 0)
        b2 = int(r["P-1 B2"] or b1)
        require(MINIMUM<=p<=high and p%2==1 and p not in rows and low_bits<=bits<=high_bits
                and not r["LL status"] and not r["PRP status"]
                and (b2>=b1>=2 or b1==b2==0),"bad effort entry")
        rows[p] = (bits,b1,b2)
    return rows


def verify_exponents(rows):
    local = exponent_sieve()
    for p in rows:
        if p-MINIMUM<len(local):
            require(local[p-MINIMUM],"composite exponent")
        else:
            require(all(p%d for d in range(3,isqrt(p)+1,2)),"composite exponent outside local sieve")


def inventory(data):
    small = parse(data["short.csv"],STOP-1,1,95)
    pm = parse(data["pm1.csv"],HIGH,1,95)
    deep = parse(data["deep.csv"],HIGH,83,95)
    require(all(row[1] for row in pm.values()),"P-1 report includes unscreened parent")
    overlap = {p for p in pm if pm[p][0]>=83}
    require(overlap=={p for p in deep if deep[p][1]} and
            all(pm[p]==deep[p] for p in overlap),"inconsistent overlap")
    control = parse(data["tf88.csv"],HIGH,88,88)
    require(control and control=={p:v for p,v in deep.items() if v[0]==88},"exact depth control")
    require(all(not data[f"tf{b}.csv"].strip() for b in range(96,100)),"inspect high-depth additions")
    broad = {**pm,**deep}
    require({p:v for p,v in broad.items() if p<STOP}==
            {p:v for p,v in small.items() if v[0]>=83 or v[1]},"missing low exponent")
    verify_exponents({**small,**broad})
    sources = {}
    old,_ = get_inputs(False,sources)
    prior = json.loads((PARENT/"ranking.json").read_bytes())
    require(all(v==prior["sources"][k] for k,v in sources.items()),"old export changed")
    changed = sorted(p for p in broad if p not in old or broad[p]!=old[p])
    require(old.keys()==broad.keys() and changed==list(IMPROVED),"different live update")
    delta = []
    for p in changed:
        require(old[p]==(81,100000,150000) and broad[p]==(81,2109000,468130320),
                "unexpected P-1 update")
        delta.append(dict(p=p,tf=broad[p][0],before=list(old[p][1:]),after=list(broad[p][1:])))
    counts = dict(short=len(small),short_through=STOP-1,pm1=len(pm),deep=len(deep),
                  overlap=len(overlap),broad=len(broad),exact_tf88=len(control),distinct=len(small|broad),
                  broad_depths={str(b):n for b,n in sorted(Counter(v[0] for v in broad.values()).items())})
    return small,broad,counts,delta


def official(data,p,row):
    bits,b1,b2 = row
    assignments = json.loads(data[f"assignments{p}.json"])
    params = assignments["parameters"]
    require(params["exp_lo"]==params["exp_hi"]==p and assignments["results_count"]==0 and
            assignments["results"]==[],"query mismatch or active assignment")
    effort = json.loads(data[f"effort{p}.json"])
    require(effort==dict(result_count=1,results=[dict(exponent=p,no_factor_to_bits=bits,
            Pm1_bound1=b1,Pm1_bound2=b2)]),"individual effort differs from report")
    page = data[f"M{p}.html"].split("</nav>")[-1]
    text = " ".join(html.unescape(re.sub("<[^>]+>"," ",page)).split())
    require(f"{p:,}".replace(","," ") in text and "No known factors, not tested for primality" in text
            and f"No factors below 2 {bits}" in text
            and f"NF-PM1 B1={b1}, B2={b2}" in text,"history mismatch")
    covered = {j for a,b in re.findall(r"TF: (\d+)-(\d+)",text) for j in range(int(a),int(b))}
    require(set(range(76,bits))<=covered,"incomplete upper trial bands")
    return dict(p=p,tf=bits,b1=b1,b2=b2,recorded_tf_start=min(covered),assignment_count=0,
                assignment_utc=assignments["timestamp"],status="no known factor, untested")


def checked_ms():
    summary = PARENT/"cuda/summary.json"
    cuda = json.loads(summary.read_bytes())
    sample, = [r for r in cuda["trials"] if r["exponent"]==REFERENCE and r["plan"]==cuda["fastest"]]
    ms = sample["checked_ms"]
    require(len(sample["seconds"])==2 and isclose(ms,1000*sum(sample["seconds"])/4096),
            "reference timing changed")
    return dict(p=REFERENCE,plan=sample["plan"],checked_ms=ms,steps=4096,
                source_sha256=sha256(summary.read_bytes()).hexdigest())


def evaluate():
    data,sources = receipts()
    short,broad,counts,delta = inventory(data)
    official_checks = [official(data,p,broad[p]) for p in CHECK]
    timing = checked_ms()
    source = DATA/"pm1prob.c"
    require(sha256(source.read_bytes()).hexdigest()==
            json.loads((DATA/"effort-ranking.json").read_bytes())["pm1_source_sha256"],"model table changed")
    survive = pm1_model(source)
    pool = short | broad
    survival = {p:survive(p,*row) for p,row in pool.items()}
    models = {}
    for name in ("gimps","mertens"):
        def denominator(p):
            b = pool[p][0]
            multiplier = GAMMA/(b-1) if name=="gimps" else 1/(b*exp(GAMMA))
            return p*survival[p]*multiplier

        def work(p):
            return denominator(p)*(p-STEPS if p==CURRENT else p)

        near = sorted(short,key=work)
        all_ranked = sorted(broad,key=work)
        winner = all_ranked[0]
        require(near[0]==FAST and winner==(REFERENCE if name=="gimps" else OTHER),"leader changed")
        # Everything absent from the combined high-depth reports has at most
        # TF82 and no P-1. Give it the smallest admissible exponent.
        multiplier = GAMMA/81 if name=="gimps" else 1/(82*exp(GAMMA))
        floor = MINIMUM*MINIMUM*multiplier
        require(work(winner)<floor and work(FAST)<floor,"additional rows may be competitive")

        def detail(p):
            relative = work(REFERENCE)/work(p)
            bits,b1,b2 = pool[p]
            return dict(p=p,digits=int(p*log10(2))+1,tf=bits,b1=b1,b2=b2,pm1_survival=survival[p],
                        one_in=denominator(p),steps=p-STEPS if p==CURRENT else p,
                        threshold_ms_vs_measured_reference=relative*timing["checked_ms"],
                        required_time_reduction_vs_measured_reference=1-relative,
                        required_time_reduction_vs_equal_speed_leader=1-work(winner)/work(p))

        short_table = [detail(p) for p in near[:5]]
        require(near[:4]==[*IMPROVED,PREVIOUS],"changed short ranking")
        models[name] = dict(short_leaders=short_table,leaders=[detail(p) for p in all_ranked[:4]],
                            active_input=detail(CURRENT),reference=detail(REFERENCE),
                            reference_rank=all_ranked.index(REFERENCE)+1,
                            short_winner_rank=all_ranked.index(FAST)+1,
                            within_one_per_mille=sum(work(p)<=work(winner)*1.001 for p in all_ranked),
                            unscreened_minimum_work_ratio=floor/work(winner))
    return dict(sources=sources,counts=counts,changed=delta,individual=official_checks,
                t4_reference=timing,models=models)


if __name__=="__main__":
    require(sys.argv[1:] in ([],["--capture"],["--record"]),"usage: audit.py [--capture | --record]")
    if sys.argv[1:]==["--capture"]:
        capture()
        print("Stored",len(urls()),"public source receipts")
    else:
        result = evaluate()
        path = HERE/"result.json"
        if sys.argv[1:]:
            with path.open("x") as f:
                json.dump(result,f,indent=2,allow_nan=False)
                f.write("\n")
        require(result==json.loads(path.read_bytes()),"offline replay differs")
        print(result["sources"],result["counts"])
        for name,model in result["models"].items():
            print(name,model["leaders"][0]["p"],model["short_leaders"][0])
