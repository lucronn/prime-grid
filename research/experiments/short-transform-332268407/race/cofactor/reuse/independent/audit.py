"""Check independent public cofactor status tables and the ranked PRP list offline."""
from decimal import Decimal, localcontext
import gzip
from hashlib import sha256
import html
import json
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def document(name, sources):
    data = gzip.decompress((HERE/(name+".gz")).read_bytes())
    url = ("http://www.primenumbers.net/prptop/" if name == "prptop.php"
           else "http://www.prothsearch.com/") + name
    sources[url] = sha256(data).hexdigest()
    return " ".join(html.unescape(re.sub("<[^>]+>", " ", data.decode("latin1"))).split())


def digits(a, m, divisor=1):
    # The correction log10(1+a^(-2^m)) is below 10^-300 for a>=2 and m>=10.
    if a == 10 and divisor == 1:
        return (1<<m)+1
    with localcontext() as ctx:
        ctx.prec = 60
        size = (1<<m)*Decimal(a).log10()-Decimal(divisor).log10()
        require(m >= 10 and 0 < size % 1 < 1-Decimal("1e-38"), "digit ambiguity")
        return int(size)+1


def audit():
    sources, rows = {}, []
    for base in (2,3,5,6,7,10,11,12):
        name = "fermat.html" if base == 2 else f"GFN{base:02d}.html"
        page = document(name, sources)
        summary = page.rsplit("Summary of factoring status",1)[1]
        statuses, rest = summary.split("Cofactor composite",1)
        require(rest and "Character unknown" in statuses, "expected status legend")
        marked = sorted(map(int,re.findall(r"(\d+)\s*\*",statuses)))
        require(marked and len(set(marked)) == len(marked), "missing or duplicate stars")
        whole = 2 if base % 2 else 1
        start = next(m for m in range(10,32) if digits(base,m,whole) >= 100_000_000)
        rows.append(dict(base=base, eligible_from=start, marked=marked,
                         eligible_marked=[m for m in marked if m>=start]))
        if base==2:
            fermat = page
    require(rows[0]["eligible_marked"] == [29,30] and
            all(not r["eligible_marked"] for r in rows[1:]), "review additional cofactor results")
    study = document("Fermat-cofactor-study.html",sources)
    require("each Fermat number and Fermat cofactor from F20 to F30" in study,"different study")
    open_cases = []
    for m,k,n in [(31,5463561471303,33),(32,1479,34)]:
        require(f" {m} {k} {n} " in fermat, "missing factor")
        q = (k << n)+1
        require(pow(2,1<<m,q)==q-1, "incorrect divisor")
        open_cases.append(dict(m=m,divisor=q,cofactor_digits=digits(2,m,q)))
    extra = document("Results.txt",sources)
    indices = list(map(int,re.findall(r"divides x?GF\((\d+),",extra)))
    require(len(indices)==extra.count("New divisibility:")==21 and min(indices)>32,
            "review additional factor data")
    top = document("prptop.php",sources)
    rank = re.search(r"Who \? When \? 1 \(10\^(\d+)-1\)/9 (\d+) ",top)
    require(rank and rank[1]==rank[2]=="8177207","changed PRP record")
    return dict(sources=sources, cofactor_tables=rows, fermat_factors=open_cases,
                study_upper_index=30, extra_factor_rows=len(indices),
                minimum_extra_factor_index=min(indices), largest_listed_prp_digits=int(rank[2]))


if __name__=="__main__":
    require(sys.argv[1:] in ([],["--record"]),"usage: audit.py [--record]")
    result = audit()
    file = HERE/"audit.json"
    if sys.argv[1:]:
        with file.open("x") as output:
            json.dump(result,output,indent=2)
            output.write("\n")
    require(result==json.loads(file.read_bytes()),"archive mismatch")
    print(result["fermat_factors"],result["largest_listed_prp_digits"])
    print([(r["base"], r["eligible_from"], max(r["marked"])) for r in result["cofactor_tables"]])
