"""Cross-check published factors independently of the archived test labels.

Use --record once to save the PrimeNet replies. Without it, verification is
offline. The complete size-band argument applies only to parents in the
factoring-effort CSVs and assumes their reported trial depths are correct.
"""
from collections import Counter
import csv
from datetime import date
from email.utils import parsedate_to_datetime
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
import sys
from urllib.parse import parse_qs, urlencode, urlsplit
from urllib.request import urlopen


HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parents[1]
PRIOR = HERE.parent / "refresh-20261216b"
LOW, HIGH = 332192807, 999999937
EXCEPTION = 1000000007
# Widen the 24-digit intervals around the low-TF parents so every query
# includes positive controls and still stays under the 1,000-row limit.
BANDS = {
    "long": (LOW, HIGH, 26, None),
    "digits25": (LOW, HIGH, 25, 25),
    "digits24-low": (LOW, 334011721, 24, 24),
    "digits24-high": (550000000, 558000000, 24, 24),
    "tf76": (340120457, 340135417, 23, 24),
}
FIRST_DAY, LAST_DAY = "2026-12-15", "2026-12-16"


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def sources():
    baseline = json.loads((PRIOR/"delta.json").read_bytes())["reports"]
    urls = {name: data["url"] for name,data in baseline.items()}
    for label, (lo,hi,digits,upper) in BANDS.items():
        params = dict(exp_lo=lo,exp_hi=hi,txt=1,dispdate=1,fac_len=digits)
        if upper is not None:
            params["max_len"] = upper
        urls[label+".html.gz"] = "https://www.mersenne.org/report_factors/?"+urlencode(params)
    recent = dict(exp_lo=LOW,exp_hi=HIGH,txt=1,dispdate=1,exp_date=FIRST_DAY,end_date=LAST_DAY)
    urls["recent.html.gz"] = "https://www.mersenne.org/report_factors/?"+urlencode(recent)
    return baseline,urls


def download(urls):
    require(not (HERE/"receipts.json").exists(),"use offline replay for saved reports")
    receipts = {}
    pending = {}
    for name,url in urls.items():
        require(url.startswith("https://www.mersenne.org/"),"wrong source")
        with urlopen(url,timeout=15) as reply:
            raw = reply.read(1_000_001)
            require(reply.status==200 and 0<len(raw)<=1_000_000,"invalid reply")
            stamp = parsedate_to_datetime(reply.headers["Date"]).isoformat()
        receipts[name] = dict(url=url,server_time=stamp,sha256=sha256(raw).hexdigest())
        pending[name] = gzip.compress(raw,mtime=0)
    for name,payload in pending.items():
        with (HERE/name).open("xb") as out:
            out.write(payload)
    with (HERE/"receipts.json").open("x") as out:
        json.dump(receipts,out,indent=2)


def load_sources():
    baseline,urls = sources()
    receipts = json.loads((HERE/"receipts.json").read_bytes())
    require(set(receipts)==set(urls),"missing report")
    data = {}
    for name,url in urls.items():
        raw = gzip.decompress((HERE/name).read_bytes())
        digest = sha256(raw).hexdigest()
        require(receipts[name]["url"]==url and receipts[name]["sha256"]==digest,"changed reply")
        if name in baseline:
            require(digest==baseline[name]["sha256"],"reconcile archive change: "+name)
        data[name] = raw.decode()
        if name.endswith(".html.gz"):
            requested = parse_qs(urlsplit(url).query)
            for field in ("exp_lo","exp_hi","fac_len","max_len","exp_date","end_date"):
                actual = re.findall(fr'name="{field}" value="([^"]*)"',data[name])
                require(actual==requested.get(field,[""]),f"server changed {field}")
    return data


def inventory(data):
    parents,classified = set(),set()
    for kind in ("prp","ll","prpcf"):
        stream = iter(data[f"all-{kind}.csv.gz"].splitlines())
        for section in stream:
            count,title = section.split(" ",1)
            require(next(stream).startswith("Exponent,"),"missing test header")
            for _ in range(int(count)):
                p = int(next(stream).split(",",1)[0])
                parents.add(p)
                if kind=="prpcf" or "factored" in title.lower():
                    classified.add(p)
    depths = {}
    for kind in ("prp","ll"):
        for row in csv.DictReader(data[f"tf-{kind}.csv.gz"].splitlines()):
            p,bits = int(row["Exponent"]),int(row["TF"])
            require(LOW<=p<=HIGH and depths.setdefault(p,bits)==bits,"TF conflict")
    known = set()
    for p in sorted(classified):
        for base in (ARCHIVE, HERE.parent):
            path = base/f"M{p}.csv"
            if path.exists():
                for row in csv.DictReader(path.read_text().splitlines()):
                    q = int(row["Factor"])
                    require(p==int(row["Exponent"]) and q>1 and pow(2,p,q)==1,"old factor failed")
                    known.add((p,q))
    require({p for p,q in known}==classified and classified.isdisjoint(depths),"factor status")
    require(parents==classified|set(depths)|{EXCEPTION},"incomplete parent partition")
    individual = json.loads(data["effort.json.gz"])
    require(individual["result_count"]==1 and individual["results"][0]["exponent"]==EXCEPTION
            and EXCEPTION>HIGH,"check exceptional parent")
    return parents,depths,known


def check_intervals(depths):
    # Every unsearched divisor of M_p has at least len(str(2^TF))
    # digits. Prove coverage of the entire remaining integer range by
    # checking each finite width and the open-ended final interval.
    counts = Counter()
    for p,bits in depths.items():
        first = len(str(1<<bits))
        counts[first] += 1
        ranges = [(a,b) for lo,hi,a,b in BANDS.values() if lo<=p<=hi]
        start_tail = min(a for a,b in ranges if b is None)
        for width in range(first,start_tail):
            require(any(a<=width and b is not None and width<=b for a,b in ranges),
                    f"missing {width}-digit band for M{p}")
    return {str(k):v for k,v in sorted(counts.items())}


def parse_factors(text,label):
    require("Query results limited" not in text,"truncated factor search")
    block, = re.findall(r"<pre [^>]+>(.*?)</pre>",text,re.S)
    lines = block.strip().splitlines()
    require(lines[0]=="Exponent,Factor,Date found" and 1<len(lines)<=1000,"bad report or row limit")
    rows = {}
    for row in csv.DictReader(lines):
        p,q = int(row["Exponent"]),int(row["Factor"])
        when = row["Date found"]
        require((p,q) not in rows and q>1 and (q-1)%(2*p)==0 and pow(2,p,q)==1,
                "duplicate or invalid divisor")
        if label=="recent":
            require(LOW<=p<=HIGH and FIRST_DAY<=date.fromisoformat(when).isoformat()<=LAST_DAY,
                    "out-of-window discovery")
        else:
            require(in_band(p,q,BANDS[label]),"unexpected factor size or exponent")
        rows[p,q] = when
    return rows


def in_band(p,q,band):
    lo,hi,a,b = band
    digits = len(str(q))
    return lo<=p<=hi and a<=digits and (b is None or digits<=b)


def audit():
    data = load_sources()
    parents,depths,known = inventory(data)
    covered = check_intervals(depths)
    bands = {}
    hits = set()
    seen = set()
    for label,band in BANDS.items():
        rows = parse_factors(data[label+".html.gz"],label)
        require(seen.isdisjoint(rows),"overlapping size queries")
        seen.update(rows)
        expected = {pair for pair in known if in_band(*pair,band)}
        require(expected<=rows.keys(),"missing known factor in "+label)
        matched = {pair for pair in rows if pair[0] in parents}
        hits.update(matched)
        bands[label] = dict(rows=len(rows),known=len(expected),matches=len(matched))
    recent = parse_factors(data["recent.html.gz"],"recent")
    require(seen.isdisjoint(recent),"de-duplicate the date and size queries")
    daily_hits = {pair for pair in recent if pair[0] in parents}
    hits.update(daily_hits)
    return dict(parents=len(parents),known_divisors=len(known),factored_parents=len({p for p,q in known}),
                covered_parents=len(depths),first_unsearched_digits=covered,above_report_cap=EXCEPTION,
                bands=bands,by_date=dict(sorted(Counter(recent.values()).items())),
                recent_hits=sorted([p,str(q)] for p,q in daily_hits),
                known_recovered=len(hits&known),additional_divisors=sorted([p,str(q)] for p,q in hits-known))


if __name__=="__main__":
    require(sys.argv[1:] in ([],["--record"]),"usage: audit.py [--record]")
    if sys.argv[1:]:
        download(sources()[1])
    result = audit()
    path = HERE/"audit.json"
    if sys.argv[1:]:
        with path.open("x") as out:
            json.dump(result,out,indent=2)
            out.write("\n")
    require(result==json.loads(path.read_bytes()),"audit changed")
    print(json.dumps(result,indent=2))
