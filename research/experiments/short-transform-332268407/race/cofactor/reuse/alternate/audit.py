"""Check FactorDB read-only reports and the historical GIMPS archive off-line."""
from hashlib import md5, sha256
from math import isqrt, log10
from pathlib import Path
from zipfile import ZipFile
import gzip
import json
import re
import sys

HERE = Path(__file__).resolve().parent


def require(condition, message):
    if not condition:
        raise ValueError(message)


def factordb():
    raw = json.loads((HERE/"fdb.json").read_bytes())
    require(raw["source"] == "https://factordb.com/rpc" and raw["resources"].startswith("ids=0,"),
            "expected read-only FactorDB RPC")
    cases = json.loads((HERE.parent.parent/"ll_radicals.json").read_bytes())["remaining_ll"]
    targets = [case["p"] for case in cases] + [1000000007]
    require(len(set(targets)) == 17, "unexpected case count")
    digits = [int(p*log10(2))+1 for p in targets]
    counts = {}
    sampled = []
    errors = {}
    controls = []
    require(len(raw["requests"]) == len(raw["responses"]) == 25, "incomplete batch")
    for i, (question, answer) in enumerate(zip(raw["requests"], raw["responses"])):
        require(i == question["id"] == answer["id"], "mispaired responses")
        params = question["params"]
        method = question["method"]
        result = answer.get("result")
        if method == "download":
            require(params == dict(table=params["table"], digits=100000000, count=10,
                                   random=False, terms=True), "query changed")
            require(not result.get("partial") and result["count"] == len(result["numbers"]),
                    "partial response")
            counts[params["table"]] = result["numbers"]
        elif method == "digit_distribution":
            require(params["count"] == 1 and result["rows"] == [], "check digit rows")
            sampled.append(params["start"])
        elif method == "get_number":
            p = int(re.fullmatch(r"2\^(\d+)-1", params["target"]["expr"])[1])
            if p == 127:
                require(result["status"] == "P" and result["term"] == "2^127-1"
                        and result["preview"] == str((1<<127)-1), "control failed")
                controls.append(p)
            else:
                errors[str(p)] = answer["error"]["message"]
    require(counts == dict(C=[], CF=[], P=[], PRP=[], U=["1"]), "new archive record")
    require(sampled == digits and controls == [127], "wrong targets or missing control")
    require(errors == {str(p):"eval: Exponent too large" for p in (targets[0],targets[-1])},
            "check direct queries")
    return dict(source=raw["source"], date=raw["date"], downloaded_terms=counts,
                parents_checked=targets, empty_digit_rows=sampled, direct_errors=errors,
                positive_controls=controls)


def primes(first, end):
    small = bytearray([1])*(isqrt(end)+1)
    keep = bytearray([1])*(end-first)
    for p in range(2,len(small)):
        if small[p]:
            small[p*p::p] = bytes(len(range(p*p,len(small),p)))
            start = (-first)%p
            keep[start::p] = bytes(len(range(start,len(keep),p)))
    for i,flag in enumerate(keep):
        if flag:
            yield first+i


def divisor(p, field):
    # DECOMP.C computes k=2*field+inc and f=2*p*k+1.
    n = int(field or b"0")
    inc = 2 if n%2 else (3 if p%4==1 else 1)
    f = 2*p*(2*n+inc)+1
    require(f.bit_length()<p and pow(2,p,f)==1, "invalid divisor")
    return f


def archive():
    mirror = gzip.decompress((HERE/"mirror.html.gz").read_bytes())
    data = (HERE/"factors.zip").read_bytes()
    require(md5(data).hexdigest() == "09447b66972574e611fe9db81dfd0d51" and
            md5(data).hexdigest().encode() in mirror, "wrong mirror file")
    source = gzip.decompress((HERE/"decomp.c.gz").read_bytes())
    require(sha256(source).hexdigest() == "8f899e852bc63970e67b07f82e4aa5a78bf70cec462e07e9183c5e2e69ac324b",
            "missing original decoder")
    with ZipFile(HERE/"factors.zip") as z:
        require(z.namelist() == ["FACTORS.CMP"], "unexpected archive")
        compressed = z.read("FACTORS.CMP")
    # The decoder consumes strictly increasing primes. Commas reset the index
    # at a given prime, except when a noninitial prefix has <=5 digits.
    anchors = list(re.finditer(rb"^(\d+),(\d*)$",compressed,re.M))
    require(len(anchors) == compressed.count(b",") == 793, "ambiguous block starts")
    for i, a in enumerate(anchors):
        first = int(a[1])
        require((i == 0 and first == 11) or i*100000 < first < (i+1)*100000,
                "out of order blocks")
        divisor(first,a[2])
    last = anchors[-1]
    stream = primes(int(last[1]),len(anchors)*100000)
    p = next(stream)
    require(p == int(last[1]), "bad starting prime")
    rows = compressed[last.start():].splitlines()
    for line in rows[1:]:
        skipped = int(line[:1] or b"0",36)
        for _ in range(skipped+1):
            p = next(stream)
        f = divisor(p,line[1:])
    require(p < 332192807, "review overlapping exponents")
    return dict(source="https://download.mersenne.ca/gimps_archive/archived_data",
                sha256=sha256(data).hexdigest(), records=compressed.count(b"\n"),
                verified_anchors=len(anchors), last_block_rows=len(rows),
                highest_exponent=p, last_factor=f)


if __name__ == "__main__":
    require(sys.argv[1:] in ([],["--record"]), "usage: audit.py [--record]")
    result = dict(factordb=factordb(), archive=archive())
    path = HERE/"audit.json"
    if sys.argv[1:]:
        with path.open("x") as f:
            json.dump(result,f,indent=2)
            f.write("\n")
    require(result == json.loads(path.read_bytes()), "unexpected results")
    print(result["archive"])
    print(result["factordb"]["downloaded_terms"])
