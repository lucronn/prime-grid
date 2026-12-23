"""Check the GPU trial intervals and the scope of the P-1 shortcut."""
import csv
import gzip
from hashlib import sha256
import json
from math import gcd, isqrt, prod
from pathlib import Path
import re

here = Path(__file__).resolve().parent
project = Path.home()/"Projects/eff-prime-search"
p = 1000000007


def verify(condition, message):
    if not condition:
        raise ValueError(message)


def read(name):
    return json.loads((here/name).read_bytes())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def interval(exponent, bits):
    return (((1 << bits)-2)//(2*exponent)+1, ((2 << bits)-2)//(2*exponent))


def count_wheel(first, last, b2):
    # Count complete periods and the leading partial period, independently
    # of the host's wheel origins and block construction.
    wheel = 4620
    total = 0
    blocks = 0
    for m in range(1, last//(b2+1)+1 if b2 else 2):
        low = max(b2+1, (first+m-1)//m)
        high = last//m
        for r in range(wheel):
            q = 2*p*m*r+1
            if q%8 not in (1,7) or gcd(q,wheel)>1 or (b2 and gcd(r,wheel)>1):
                continue
            n = (high-r)//wheel - (low-1-r)//wheel
            total += n
            blocks += (n+8191)//8192
    return blocks, total


def gpu(mode, first, last, b2):
    report = read(f"gpu-{mode}.json")
    for name,expected in report["hashes"].items():
        folder = project if name.startswith("pm1_complement.") else here
        verify(digest(folder/name)==expected, f"changed {name}")
    lines = report["output"]
    controls = set()
    for line in lines[:4]:
        exponent = int(re.search(r"known p=(\d+)",line)[1])
        hits = list(map(int,re.findall(r" k=(\d+)",line)))
        verify(len(hits)==7 and len(set(hits))==1, "control coverage")
        q = 2*exponent*hits[0]+1
        verify(q.bit_length()==68 and pow(2,exponent,q)==1, "invalid control")
        controls.add(q)
    verify(len(controls)==4, "control count")
    verify(lines[4]==f"interval first={first} last={last}", "interval endpoints")
    prefix = f"p={p} paired={int(bool(b2))} "
    verify(lines[5].startswith("sample "+prefix) and lines[6].startswith(mode+" "+prefix),
           "missing sample or band")
    fields = dict(re.findall(r"(\w+)=([.0-9]+)",lines[6]))
    blocks, total = count_wheel(first,last,b2)
    verify(int(fields["blocks"])==blocks and int(fields["positions"])==total, "wheel count")
    verify(int(fields["hits"])==0 and not report["verified_hits"], "check divisor")
    return dict(positions=total, blocks=blocks, powers=int(fields["powers"]),
                gpu_phase_seconds=float(fields["seconds"]),
                seconds=report["wall_with_startup_and_controls"])


def transferable():
    effort = {}
    for kind in ("ll","prp"):
        with gzip.open(here/f"tf-{kind}.csv.gz","rt") as stream:
            for row in csv.DictReader(stream):
                exponent = int(row["Exponent"])
                b1 = int(row["P-1 B1"] or 0)
                b2 = int(row["P-1 B2"] or b1)
                bits = int(row["TF"])
                values = bits,b1,b2
                verify(effort.setdefault(exponent,values)==values, "inconsistent screening")
    eligible = []
    for exponent,(bits,b1,b2) in effort.items():
        start,end = interval(exponent,bits)
        if end < b1*b1:
            eligible.append(dict(p=exponent,bits=bits,b1=b1,b2=b2,max_m=end//(b2+1),
                                 raw_slots=end-start+1))
    verify(len(effort)==read("coverage.json")["no_known_factor"],"missing reports")
    return dict(parents=len(effort),eligible=eligible)


def coverage_sample():
    """Measure main-candidate coverage across the next band in 16 disjoint windows."""
    record = json.loads((here.parents[2]/"prime-candidate-shortcut/20261215/effort-ranking.json")
                        .read_bytes())["current"]
    exponent,bits,b1,b2 = (record[k] for k in ("exponent","tf_bits","b1","b2"))
    verify((exponent,bits,b1,b2)==(332268407,82,100000,1000000),"different candidate")
    first,last = interval(exponent,bits)
    sieve = bytearray([1])*(b2+1)
    sieve[:2] = bytes(2)
    for r in range(2,isqrt(b2)+1):
        if sieve[r]:
            sieve[r*r::r] = bytes(len(range(r*r,b2+1,r)))
    # Dividing each multiple of r^j by r exactly once for each j gives
    # k/gcd(k, lcm(1..B1)). The stage-two multiplier must be one prime.
    factors = []
    maximums = []
    forbidden = []
    for r in range(2,b1+1):
        if not sieve[r]:
            continue
        if 2 < r < 4096:
            forbidden.append((r,-pow(2*exponent,-1,r)%r))
        t = r
        while t<=b1:
            factors.append((t,r))
            t *= r
        maximums.append(t//r)
    smooth = prod(maximums)
    size = 1<<18
    regions = []
    for index in range(16):
        start = first + (last-first-size+1)*(2*index+1)//32
        keep = bytearray((2*exponent*k+1)%8 in (1,7) for k in range(start,start+4))*(size//4)
        for s,a in forbidden:
            i = (a-start)%s
            keep[i::s] = bytes(len(range(i,size,s)))
        rem = list(range(start,start+size))
        for power,r in factors:
            for i in range(-start%power,size,power):
                if keep[i]:
                    rem[i] //= r
        sample = [i for i,v in enumerate(keep) if v]
        for i in sample[::513]:
            k = start+i
            verify(rem[i]==k//gcd(k,smooth), "incorrect smooth part")
        one = sum(rem[i]==1 for i in sample)
        two = sum(b1<rem[i]<=b2 and sieve[rem[i]] for i in sample)
        regions.append(dict(start=start, candidates=len(sample), direct=one, extra=two))
    total = sum(r["candidates"] for r in regions)
    covered = sum(r["direct"]+r["extra"] for r in regions)
    return dict(p=exponent,lower=first,upper=last,b1=b1,b2=b2,windows=regions,
                raw=len(regions)*size,survivors=total,covered=covered,share=covered/total,
                ideal_power_only_speedup=total/(total-covered))


def analyze():
    previous = read("effort-1000000007.json")
    info, = previous["report"]["results"]
    b1,b2 = info["Pm1_bound1"],info["Pm1_bound2"]
    verify((info["exponent"],info["no_factor_to_bits"],b1,b2)==(p,67,11000000,2800010640),
           "unexpected historical coverage")
    first,last = interval(p,67)
    verify(last < b1*b1 and last//(b2+1)==52,"outside paired sieve domain")
    plain = gpu("plain",first,last,0)
    paired = gpu("band",first,last,b2)
    exceptions = read("powers-left.json")
    cpu = exceptions["result"]
    verify(exceptions["source_sha256"]==digest(here/"powers-left.cpp")
           and exceptions["include_sha256"]==digest(project/"factor_interval_montgomery.cpp")
           and cpu["p"]==p and cpu["b1"]==b1 and cpu["first_k"]==first and cpu["last_k"]==last
           and not cpu["factors"] and sum(cpu["by_exponent"].values())==cpu["powmod_count"],
           "exception coverage")
    seconds = paired["seconds"]+cpu["wall_seconds"]
    powers = paired["powers"]+cpu["powmod_count"]
    return dict(p=p,source=previous["url"],first=first,last=last,raw=last-first+1,
                plain=plain,paired=paired,exceptions=cpu,combined_seconds=seconds,
                speedup=plain["seconds"]/seconds,combined_powers=powers,
                fraction_avoided=1-powers/plain["powers"],archive=transferable(),
                main=coverage_sample())


if __name__=="__main__":
    print(json.dumps(analyze(),indent=2))
