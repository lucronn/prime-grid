"""Build a cheap exact symbol table for a time-split test of Mersenne filters."""
from collections import Counter
import csv
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
RACE = HERE.parent
CF = RACE/"cofactor"
WORK = RACE.parents[1]/"prime-candidate-shortcut/20261215"
PROJECT = Path.home()/"Projects/eff-prime-search"
PRIMES = "https://www.mersenne.org/primes/"
NAMES = ("old_primes", "new_primes", "certificates", "verified_composites", "candidates")
sys.path.insert(0,str(PROJECT))
from rank_public_effort import MINIMUM, exponent_sieve

def check(ok,why):
    if not ok:
        raise ValueError(why)

def source(path,expected):
    data=gzip.decompress(path.read_bytes())
    check(sha256(data).hexdigest()==expected,"changed source "+path.name)
    return data.decode().splitlines()

def sets():
    html=gzip.decompress((HERE/"primes.html.gz").read_bytes()).decode()
    report=html.split('<table id="report1"')[1].split('</table>',1)[0]
    exps=[int(p) for p in re.findall(r'<sup><a href="/M(\d+)"',report)]
    check(len(exps)==52 and exps==sorted(set(exps)) and exps[-1]==136279841,
          "known Mersenne prime list changed")
    old=[p for p in exps if 13<=p<10**7]
    new=[p for p in exps if p>=10**7]
    check(len(old)==34 and len(new)==14 and min(new)==13466917,"historical split")
    ranking=json.loads((WORK/"effort-ranking.json").read_bytes())
    trial=source(WORK/ranking["input"],ranking["report_sha256"])
    flags=exponent_sieve()
    candidates=[]
    for row in csv.DictReader(trial):
        p=int(row["Exponent"])
        check(flags[p-MINIMUM] and int(row["TF"])>=76 and not row["PRP status"]
              and not row["LL status"],"incorrect training population")
        candidates.append(p)
    check(len(set(candidates))==len(candidates)==60057,"changed training population")

    # Verified archived PRP negatives, with public TF depth at least 76.
    # The low word of a correct residue 3^(M-1) must be 1 for prime M.
    docs=json.loads((CF/"coverage.json").read_bytes())["sources"]
    def archived(name):
        return source(CF/name,docs[name]["sha256"])
    depth={int(t["Exponent"]):int(t["TF"]) for t in csv.DictReader(archived("tf-prp.csv.gz"))}
    lines=archived("all-prp.csv.gz")
    n=int(lines[0].split()[0])
    check(" Verified PRP test results" in lines[0],"unexpected PRP section")
    prps=set()
    for row in csv.DictReader(lines[1:n+2]):
        p=int(row["Exponent"])
        if (row["ResidueType"]=="1" and row["ResidueBase"]=="3" and depth.get(p,0)>=76
            and not row["Error code"].strip("0") and int(row["Residue"],16)!=1):
            prps.add(p)
    check(prps and not prps.intersection(candidates),"verified composites leaked into training")

    # Additional negatives with explicit individual factors.  Include
    # only parents whose smallest published factor is at least 2^76.
    history=json.loads((WORK/"deep-screen.json").read_bytes())
    minima={}
    for item in history["sources"]:
        raw="\n".join(source(WORK/item["file"],item["sha256"]))
        rows=re.search(r"<pre [^>]+>(.*?)</pre>",raw,re.S)[1]
        for row in csv.DictReader(rows.strip().splitlines()):
            p,q=int(row["Exponent"]),int(row["Factor"])
            check(1<q and q.bit_length()<p and pow(2,p,q)==1,"invalid factor")
            minima[p]=min(minima.get(p,q),q)
    explicit={p:q for p,q in minima.items() if q>=1<<76}
    check(len(explicit)==77 and not set(explicit).intersection(candidates+list(prps)),
          "certificate overlap or changed count")
    return dict(zip(NAMES,[old,new,sorted(explicit),sorted(prps),sorted(candidates)]))

def jacobi(a,n):
    result=1
    while a:
        a%=n
        if not a:
            break
        while a%2==0:
            a//=2
            if n%8 in (3,5):
                result=-result
        if a%4==n%4==3:
            result=-result
        a,n=n,a
    return result if n==1 else 0

def verify(p,negative,nonunit):
    # Independent direct reductions for small p and reciprocal reductions
    # on exact integer traces for large p. For odd p the symbol of 2 is +1.
    m=(1<<p)-1 if p<=25000 else 0
    s=4
    for i in range(10):
        s=s*s-2
        if m:
            s%=m
            sign=jacobi(s,m)
        else:
            odd=s//2
            sign=jacobi((pow(2,p,odd)-1)%odd,odd)
            if odd%4==3:
                sign=-sign
        actual=0 if nonunit>>i&1 else (-1 if negative>>i&1 else 1)
        check(actual==sign,f"Jacobi mismatch at {p}, index {i+1}")

def execute(groups):
    requested=sorted(p for group in groups.values() for p in group)
    check(len(requested)==len(set(requested)),"population overlap")
    code=(HERE/"symbols.cpp").read_bytes()
    with tempfile.TemporaryDirectory(dir=HERE) as t:
        binary=Path(t)/"symbols"
        subprocess.run(["clang++","-O2","-std=c++17","-isystem","/opt/homebrew/include",
                        str(HERE/"symbols.cpp"),"-L/opt/homebrew/lib","-lgmpxx","-lgmp","-o",binary],
                       timeout=20,check=True)
        text=subprocess.check_output(["nice","-n","15",binary],text=True,timeout=35,
                                     input="".join(f"{p}\n" for p in requested))
    values={}
    divisors={}
    for line in text.splitlines():
        kind,number,x,y=line.split()
        p,a,b=map(int,(number,x,y))
        if kind=="gcd":
            check(1<b and b.bit_length()<p and pow(2,p,b)==1,"invalid early gcd")
            divisors.setdefault(p,[]).append([a,b])
        else:
            check(kind=="row" and 0<=a<1024 and 0<=b<1024 and not a&b,"symbol encoding")
            check(b==sum(1<<(i-1) for i,_ in divisors.get(p,[])),"gcd consistency")
            values[p]=a,b
    check(list(values)==requested,"missing or duplicate exponents")
    samples=set(requested[::499]+requested[-1:]+groups["old_primes"]+groups["new_primes"]+
                groups["certificates"]+list(divisors))
    for p in samples:
        verify(p,*values[p])
    result=dict(primes_source=PRIMES,code=sha256(code).hexdigest(),checksum=sha256(text.encode()).hexdigest(),
                checked_symbols=len(samples)*10,counts={k:len(v) for k,v in groups.items()},
                nonunits=[dict(p=p,terms=items) for p,items in divisors.items()],
                prime_signatures={str(p):values[p][0] for p in groups["old_primes"]+groups["new_primes"]},
                histograms={})
    for k,group in groups.items():
        counts=Counter(values[p][0] for p in group if not values[p][1])
        result["histograms"][k]=[counts[i] for i in range(1024)]
    result["current"]={"p":332268407,"negative":values[332268407][0],"nonunit":values[332268407][1]}
    return result

if __name__=="__main__":
    if sys.argv[1:]==["--record"] and not (HERE/"primes.html.gz").exists():
        with urlopen(PRIMES,timeout=15) as response:
            data=response.read(400001)
            check(len(data)<=400000 and b"Known Mersenne Prime" in data,"invalid prime list")
        with (HERE/"primes.html.gz").open("xb") as f:
            f.write(gzip.compress(data,mtime=0))
    report=execute(sets())
    if sys.argv[1:]==["--record"]:
        with (HERE/"symbols.json").open("x") as f:
            json.dump(report,f,indent=2)
    check(json.loads((HERE/"symbols.json").read_bytes())==report,"symbol replay changed")
    print({k:v for k,v in report.items() if k not in ("histograms","prime_signatures")})
