"""Join archived tests with the factor-effort reports and two local trial intervals."""
from collections import Counter
import csv
import gzip
from hashlib import sha256
import json
from math import gcd, isqrt, lcm, prod
from pathlib import Path
import re
import subprocess
import sys


root = Path(__file__).resolve().parent
sys.path.insert(0,str(Path.home()/"Projects/eff-prime-search"))
from cofactor_screen import get_factors, traces
base = "https://www.mersenne.org"
reports = "exp_lo=332192807&exp_hi=1999999973"
effort = "exp_lo=332192807&exp_hi=999999999&bits_lo=1&bits_hi=99&txt=1&download=1"
sources = {}


def verify(ok, message):
    if not ok:
        raise ValueError(message)


def document(name, url):
    raw = gzip.decompress((root/name).read_bytes())
    sources[name] = dict(url=url, sha256=sha256(raw).hexdigest())
    return raw.decode()


def read_tests(test):
    text = document(f"all-{test}.csv.gz", f"{base}/report_{test}/?{reports}&txt=2")
    lines = iter(text.splitlines())
    for line in lines:
        if not line:
            continue
        count, section = line.split(" ",1)
        fields = next(lines).split(",")
        records = csv.DictReader((next(lines) for _ in range(int(count))), fieldnames=fields)
        for r in records:
            p = int(r["Exponent"])
            # The public report masks the last byte for unverified tests.
            pattern = "[0-9a-fA-F]{14}__" if "Unverified" in section else "[0-9a-fA-F]{16}"
            verify(332192807 <= p <= 1999999973 and re.fullmatch(pattern,r["Residue"]),
                   f"invalid {section} result for M{p}")
            yield p, r["Residue"].upper(), r.get("ResidueType"), section


def check_proofs(records):
    data = json.loads(document("proof.json.gz", f"{base}/report_proof/?{reports}&f=j"))
    verify(data["numresults"] == len(data["results"]), "truncated proof data")
    count = 0
    for exponent, info in data["results"].items():
        for test in info["prp"]:
            key = (int(exponent),test["prp_PRP_result64"].upper(),test["prp_PRP_result64_type"])
            verify(key in records and test["prp_prp_base"] == "3", "unmatched result in proof archive")
            for cert in test["certs"]:
                verify(cert["proof_prp"] in ("0", None), "possible prime in proofs")
            count += 1
    return dict(exponents=len(data["results"]), matched=count)


def extra_square(remaining, ll_records):
    # Verify the Frobenius identity against direct iteration for four
    # small prime cofactors representing the four possible classes.
    classes = set()
    for p,c in [(29,2089),(37,223),(11,89),(11,23)]:
        m = (1<<p)-1
        f,rem = divmod(m,c)
        verify(rem == 0 and all(c%d for d in range(2,isqrt(c)+1)), "invalid LL control")
        v = 4
        for _ in range(p-1):
            v = (v*v-2)%m
        sign = 1 if c%12 in (1,11) else -1
        expected = sign*traces(abs(f*sign+1)//2,c)[0]%c
        verify(v%c == expected, "one-extra-square identity failed")
        classes.add(c%24)
    verify(classes == {1,7,17,23}, "incomplete LL controls")
    rows = []
    word = 1<<64
    for p,low,_,section in ll_records:
        if p not in remaining:
            continue
        verify("Factored" in section, "expected final LL word")
        _,divisors = get_factors(root,p,False)
        f = prod(divisors)
        period = lcm(*(q-1 if q%12 in (1,11) else q+1 for q in divisors))
        verify(traces(period,f) == (2,4), "bad period of the known factors")
        a = traces(pow(2,p-2,period),f)[0]
        # Every compatible lift of the LL word L has the form L0+j*f*2^64.
        l0 = a + f*((int(low,16)-a)*pow(f,-1,word)%word)
        verify(l0%f == a and l0%word == int(low,16) and gcd(f,word) == 1,
               "inconsistent LL lift")
        # For each quotient 0 <= j < 2^64, the interval of L with
        # floor((L^2-2)/M)=j has width greater than sqrt(M)/2^34.
        # Each such interval lies inside [0,M) and contains a compatible L.
        width_bits = (p-1)//2-34
        verify(p>130 and width_bits >= (f*word).bit_length(), "insufficient width")
        rows.append(dict(p=p, c_mod_24=7*pow(f,-1,24)%24, low=low, l_mod_f=str(a),
                         lift_spacing_bits=(f*word).bit_length(), width_bits_lower_bound=width_bits))
    verify(len(rows) == len(remaining), "missing LL case")
    return dict(classes_tested=sorted(classes), cases=rows)


def trial():
    first = root/"trial-1000000007.json"
    one = json.loads(first.read_bytes())
    two = json.loads((root/"trial64-1000000007.json").read_bytes())
    verify(two["prior_sha256"] == sha256(first.read_bytes()).hexdigest(), "broken interval chain")
    p = 1000000007
    start = 1
    total, seconds = 0, 0
    for data, bits, binary in [(one,63,"interval"),(two,64,"interval64")]:
        verify(data["prp_sha256"] == sha256((root/"all-prp.csv.gz").read_bytes()).hexdigest()
               and data["executable"] == sha256((root/binary).read_bytes()).hexdigest(),
               "trial input or executable changed")
        result = data["result"]
        end = ((1 << bits)-2)//(2*p)
        verify((result["p"],result["first_k"],result["last_k"],result["raw_k"]) ==
               (p,start,end,end-start+1) and result["first_q"] == 2*p*start+1
               and result["last_q"] == 2*p*end+1 and not result["factors"], "incomplete trial")
        total += result["powmod_count"]
        seconds += result["wall_seconds"]
        start = end+1
    for bits, (e, q) in two["controls"].items():
        k, rem = divmod(q-1,2*e)
        verify(not rem and pow(2,e,q) == 1 and q.bit_length() == int(bits), "bad control")
        log = subprocess.check_output([root/"interval64",str(e),str(max(1,k-60)),str(k+60)], text=True)
        verify(q in json.loads(re.search(r"factors=(.*)",log)[1]), "missed control")
    return dict(p=p, bits=64, possible_k=end, tested=total, elapsed=seconds,
                controls=len(two["controls"]), hits=[])


def analyze():
    data = {test:list(read_tests(test)) for test in ("prp","ll","prpcf")}
    whole = {test:{row[0] for row in records} for test,records in data.items()}
    combined = set.union(*whole.values())
    verify(all(p%2 and all(p%d for d in range(3,isqrt(p)+1,2)) for p in combined),
           "nonprime exponent")
    proof = check_proofs({row[:3] for test in ("prp","prpcf") for row in data[test]})
    summary = json.loads((root/"summary.json").read_bytes())
    screened = {item["p"] for item in summary["results"]+summary["lucas_lehmer"]["results"]}
    remaining = {item["p"] for item in summary["lucas_lehmer"]["outside_method"]}
    below = {item["p"] for item in summary["below_threshold"]}
    no_factor = {}
    factored = set()
    for test in ("prp","ll"):
        raw = document(f"tf-{test}.csv.gz",f"{base}/report_factoring_effort/?{effort}&{test}=1")
        rows = list(csv.DictReader(raw.splitlines()))
        no_factor[test] = {int(r["Exponent"]):r for r in rows}
        known = {p for p,_,_,section in data[test] if "Factored" in section}
        without = set(no_factor[test])
        verify(len(rows) == len(without) and not without & known and
               without | known == {p for p in whole[test] if p < 10**9}, "archive coverage gap")
        factored.update(known)
    verify(factored == screened | remaining | below, "unexamined factored report")
    counts = Counter(row[0] for group in data.values() for row in group)
    verify(all(counts[p] == 1 for p in remaining), "additional result for unresolved LL test")
    special = combined - factored - whole["prpcf"] - set(no_factor["prp"]) - set(no_factor["ll"])
    verify(special == {1000000007} and (1000000007,"7F7891AA9317B6E5","1") in
           {row[:3] for row in data["prp"]}, "unexpected unclassified result")
    uncovered = [dict(p=p,tf=int(r["TF"])) for p,r in no_factor["prp"].items()
                 if not r["P-1 B1"] and not r["P-1 B2"]]
    return dict(sources=sources, records={test:len(rows) for test,rows in data.items()},
                unique_exponents=len(combined), proofs=proof,
                no_known_factor=len(set(no_factor["prp"])|set(no_factor["ll"])),
                below_threshold=sorted(below), screened=len(screened),
                remaining_ll=sorted(remaining), ll_lifts=extra_square(remaining,data["ll"]),
                extra_verified_cf=sorted(whole["prpcf"]-factored),
                outside_effort_report=trial(), prp_without_recorded_pm1=uncovered)


if __name__ == "__main__":
    print(json.dumps(analyze(),indent=2))
