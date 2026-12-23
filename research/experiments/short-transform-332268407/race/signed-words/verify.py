"""Verify the two exported sieve grids and apply exact algebraic exclusions."""
from collections import Counter
import gzip
from hashlib import sha256
import json
from math import fsum, isclose, isqrt, log10
from pathlib import Path
import struct
import sys
import zlib

from algebra import exclusions, FIRST_N, ROWS, MAX_U
import control

HERE = Path(__file__).resolve().parent
OLD = HERE.parents[2]/"prime-candidate-shortcut/20261215/signed-pairs-n332192807"
WIDTH = MAX_U+1
SIZE = ROWS*WIDTH
BYTES = SIZE//8
MISSING = 2**32-1


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def digest(data):
    return sha256(data).hexdigest()


def read(name):
    return json.loads((HERE/name).read_bytes())


def prime_count(n):
    # Count primes without enumerating them. Retain counts only at the
    # distinct integer quotients floor(n/i), closed under division.
    root = isqrt(n)
    values = [n//i for i in range(1,root+1)]
    values.extend(range(values[-1]-1, 0, -1))
    counts = {v:v-1 for v in values}
    for p in range(2,root+1):
        if counts[p] == counts[p-1]:
            continue
        prior = counts[p-1]
        for v in values:
            if v<p*p:
                break
            counts[v] -= counts[v//p]-prior
    return counts[n]


def package():
    ledger = read("budget.json")
    job, = ledger["history"]
    checked = read("checked.json")
    result = read("result.json")
    report = result["report"]
    require(ledger["active"] is None and job["gpu"]=="T4" and
            job["release_meter"]["rate"]==job["release_meter"]["count"]==0 and
            0<job["peak_rate"]<=1.32 and job["started"]<result["timestamp"]<job["released"],
            "unconfirmed T4 run or release")
    require(checked["sources"] == result["sources"] == job["sources"] == report["sources"]
            and digest(result["text"].encode()) == report["digest"], "transcript differs")
    for name,expected in {**checked["sources"], **checked["tests"]}.items():
        require(digest((HERE/name).read_bytes())==expected, "input differs: "+name)
    require(control.run()==read("control.json"), "controls differ")
    packed = (HERE/"sieve.zlib").read_bytes()
    require(digest(packed)==report["archive"] and
            [digest(packed[i:i+(4<<20)]) for i in range(0,len(packed),4<<20)]==report["pieces"],
            "export differs")
    data = zlib.decompress(packed)
    require(len(data)==2*BYTES+8*WIDTH, "truncated archive")
    first = int.from_bytes(data[:BYTES],"little")
    change = int.from_bytes(data[BYTES:2*BYTES],"little")
    require(first & change == change, "eliminated input reinstated")
    raw = dict(bits26=data[:BYTES], bits31=(first^change).to_bytes(BYTES,"little"),
               row26=data[2*BYTES:-4*WIDTH],row31=data[-4*WIDTH:])
    require({name:digest(value) for name,value in raw.items()}==report["hashes"], "grid differs")
    return raw, result["text"].splitlines(), report["seconds"], ledger["elapsed_estimate"]


def timings(lines, raw):
    it = iter(lines)
    label,n,width,rows,small,setup = next(it).split()
    require(label=="start" and tuple(map(int,(n,width,rows,small))) ==
            (FIRST_N,WIDTH,ROWS,prime_count(1<<14)-1), "incorrect initial range")
    bench = []
    bands = []
    grids = {}
    for depth in range(15,32):
        if depth in (26,31):
            first, last = (33554467,38118869) if depth==26 else (1073741827,1079200387)
            require(prime_count(last)-prime_count(first-1)==1<<18, "sample size changed")
            samples = [[],[],[]]
            for i,mode in enumerate((0,1,2,0,1,2,2,1,0)):
                tag, h, count, a, b, kind, time = next(it).split()
                require(tag=="bench" and tuple(map(int,(h,count,a,b,kind))) ==
                        (depth-14,1<<18,first,last,mode) and float(time)>0, "benchmark mismatch")
                if i>=3:
                    samples[mode].append(float(time))
            ordinary, blocks, words = map(sum,samples)
            bench.append(dict(depth=depth,first=first,last=last,primes=1<<18,
                              single=samples[0],blocks=samples[1],words=samples[2],
                              block_speedup=ordinary/blocks,word_speedup=ordinary/words))
        tag,bits,primes,word,block,wall = next(it).split()
        require(tag=="done" and int(bits)==depth and int(primes)==prime_count(1<<depth)-1
                and float(wall)>=max(float(word),float(block))>0, "bad interval")
        bands.append(dict(depth=depth,primes=int(primes),word=float(word),block=float(block)))
        if depth in (26,31):
            tag,d,left,excluded,count = next(it).split()
            survivors = int.from_bytes(raw[f"bits{depth}"],"little").bit_count()
            require(tag=="audit" and (d,count)==(bits,primes) and int(left)==survivors
                    and int(excluded)==SIZE-survivors, "bitmap count mismatch")
            grids[str(depth)] = dict(left=survivors,excluded=SIZE-survivors)
    tag,word,block,wall=next(it).split()
    require(tag=="total" and not list(it) and
            all(isclose(float(value),fsum(b[key] for b in bands),abs_tol=2e-8)
                for value,key in ((word,"word"),(block,"block"))), "incomplete run")
    return dict(benchmarks=bench,totals=grids,odd_primes=bands[-1]["primes"],
                small_both_s=float(setup),words_s=float(word),blocks_s=float(block),
                executable_s=float(wall))


def check_row(raw):
    prior = OLD/"factors.u32.gz"
    require(digest(prior.read_bytes())=="0147c7dbb2076df052ab446069bdb509506fa56157eb02c8d744b547ea8b1b79",
            "previous sieve changed")
    with gzip.open(prior,"rb") as stream:
        stream.seek(4*((1<<24)-WIDTH)//2)
        values = struct.unpack(f"<{WIDTH}I",stream.read(4*WIDTH))
    checks = {}
    for depth in (26,31):
        row = struct.unpack(f"<{WIDTH}I",raw[f"row{depth}"])
        if depth==26:
            require(tuple(q or MISSING for q in values)==row, "old signed sieve differs")
        count = 0
        for col,q in enumerate(row):
            u = 2*col+1-WIDTH
            flag = (raw[f"bits{depth}"][col//8]>>(col%8))&1
            require(bool(flag)==(q==MISSING), "first-row bit mismatch")
            if q!=MISSING:
                require(2<q<1<<depth and (u*pow(2,FIRST_N,q)+1)%q==0, "false factor")
                count+=1
        checks[str(depth)] = count
    require(row[WIDTH//2-1]==(1<<31)-1, "known M31 hit missing")
    return checks


def filtered(raw):
    result = bytearray(raw["bits31"])
    all_cases, new = Counter(), Counter()
    for row,col,kind in exclusions():
        require(0<=row<ROWS and 0<=col<WIDTH, "outside bitmap")
        byte,bit = divmod(row*WIDTH+col,8)
        all_cases[kind]+=1
        if result[byte] & (1<<bit):
            new[kind]+=1
            result[byte] ^= 1<<bit
    remaining = int.from_bytes(result,"little").bit_count()
    require(remaining+sum(new.values())==int.from_bytes(raw["bits31"],"little").bit_count(),
            "filter discrepancy")
    plus = sum(int.from_bytes(result[i+WIDTH//16:i+WIDTH//8],"little").bit_count()
               for i in range(0,BYTES,WIDTH//8))
    return result, dict(algebraic=dict(all_cases),additional=dict(new),remaining=remaining,
                        minus=remaining-plus,plus=plus,survivor_sha256=digest(result))


def analyze():
    raw, lines, elapsed, units = package()
    report = timings(lines,raw)
    require(0<report["executable_s"]<=elapsed,"invalid duration")
    report["verified_first_row"] = check_row(raw)
    grid, algebra = filtered(raw)
    report.update(algebra,rows=ROWS,width=WIDTH,candidates=SIZE,first_n=FIRST_N,last_n=FIRST_N+ROWS-1,
                  min_digits=int(FIRST_N*log10(2))+1,
                  max_digits=int((FIRST_N+ROWS-1)*log10(2)+log10(MAX_U))+1,
                  estimated_units=units,program_seconds=elapsed)
    return grid, report


if __name__=="__main__":
    require(sys.argv[1:] in ([], ["--record"]), "usage: verify.py [--record]")
    grid, report = analyze()
    if sys.argv[1:]:
        with (HERE/"audit.json").open("x") as out:
            json.dump(report,out,indent=2)
            out.write("\n")
    require(report==read("audit.json"), "replay differs")
    print(json.dumps(report,indent=2))
