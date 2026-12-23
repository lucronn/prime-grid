"""Check for new archived tests, newly factored parents, and the target's status."""
import csv
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
import sys
from urllib.request import urlopen

here = Path(__file__).resolve().parent
archive = here.parents[1]
folder = here/"snapshot"

def read(source, url, fetch):
    path=folder/source
    if fetch and not path.exists():
        with urlopen(url,timeout=12) as r:
            raw=r.read(1_000_001)
            assert len(raw)<=1_000_000 and r.status==200
        with path.open("xb") as out:
            out.write(gzip.compress(raw,mtime=0))
    return gzip.decompress(path.read_bytes())

def lines(data):
    return {int(r[0]):r for r in csv.reader(data.decode().splitlines()) if r and r[0].isdigit()}

def factor_status(text):
    section=""
    seen=set()
    for line in text.decode().splitlines():
        if re.match(r"\d+ .*test results", line):
            section=line
        if re.match(r"\d+,",line) and "factored" in section.lower():
            seen.add(int(line.split(",")[0]))
    return seen

def inspect(fetch=False):
    sources=json.loads((archive/"coverage.json").read_bytes())["sources"]
    delta={}
    for name in ("all-prp.csv.gz","all-ll.csv.gz","all-prpcf.csv.gz","tf-prp.csv.gz","tf-ll.csv.gz"):
        source=sources[name]
        old=gzip.decompress((archive/name).read_bytes())
        assert sha256(old).hexdigest()==source["sha256"]
        new=read(name,source["url"],fetch)
        a,b=lines(old),lines(new)
        assert b and len(new)>len(old)*.9
        delta[name]=dict(url=source["url"],sha256=sha256(new).hexdigest(),
            new=sorted(b.keys()-a.keys()),removed=sorted(a.keys()-b.keys()),
            newly_factored=sorted(factor_status(new)-factor_status(old)))
    target=json.loads((archive/"effort-1000000007.json").read_bytes())
    fresh=json.loads(read("effort.json.gz",target["url"],fetch))
    assert fresh==target["report"]
    row=lines(read("all-prp.csv.gz",sources["all-prp.csv.gz"]["url"],False))[1000000007]
    assert row[3:8]==["7F7891AA9317B6E5","0","1","3",""]
    check=lines(read("tf-prp.csv.gz",sources["tf-prp.csv.gz"]["url"],False))
    return dict(reports=delta, parent=target, word=row[3],
        new_prp_effort={str(p):check[p][1:] for p in delta["all-prp.csv.gz"]["new"] if p in check})

if __name__=="__main__":
    fetch=sys.argv[1:]==["--record"]
    if fetch:
        folder.mkdir(exist_ok=True)
    result=inspect(fetch)
    if fetch:
        with (folder/"delta.json").open("x") as f: json.dump(result,f,indent=2)
    assert result==json.loads((folder/"delta.json").read_bytes())
    print(result["new_prp_effort"])
    print({k:v['newly_factored'] for k,v in result['reports'].items()})
