"""Audit the literal arithmetic, edge GPU runs, comparisons and contiguous search."""
import ctypes
import json
import random
from statistics import mean
import sys
import scan
from scan import s, require, guarded, here, start, sample, span, limits

receipt = here/"comparison.json"
order = ("signed","wide","wide","signed")
B = 1<<30
R = B**3


def check_arithmetic(out,lock):
    # Compile precisely the OpenCL square as scalar C++ for a separate
    # check against a single arbitrary-precision division in Python.
    source = (here/"wide.cl").read_text().split("inline ulong2 residue")[0]
    source = s.replace_one(source,"inline void square",'extern "C" void square')
    (out/"scalar.cpp").write_text("using uint=unsigned; using ulong=unsigned long;\n"+source)
    guarded(["clang++","-std=c++20","-O3","-dynamiclib","scalar.cpp","-o","test.dylib"],out,lock)
    fn = ctypes.CDLL(str(out/"test.dylib")).square
    Word = ctypes.c_uint32
    Triple = Word*3
    fn.argtypes = (Triple,Triple,Word,Word)
    fn.restype = None

    def words(n):
        return Triple(*(n>>(30*i)&(B-1) for i in range(3)))

    rng = random.Random(930)
    count = 0
    for width in range(65,89):
        cap = 1<<width
        moduli = [cap-j+1 for j in (16,B,1<<60)]+[cap//2+1]
        moduli.extend(rng.randrange(cap//32,cap//16)*16+1 for _ in range(64))
        for q in moduli:
            inverse = pow(-q,-1,2*R)
            # The literal kernel inverts the low word. Its extra bit
            # already accounts for the next word's parity separately.
            low_inverse = pow(-(q % B),-1,2*B)
            for a in (0,1,B-1,B,B*B-1,q//2,q-1,q,q+1,2*q-1,rng.randrange(2*q)):
                for bit in (0,1):
                    x = words(a)
                    fn(x,words(q),low_inverse,bit)
                    divisor = R<<bit
                    correction = a*a*inverse%divisor
                    expected,rem = divmod(a*a+q*correction,divisor)
                    require(not rem and 0<=expected<2*q and list(x)==list(words(expected)),
                            f"scalar square mismatch q={q} a={a} bit={bit} got={list(x)} want={list(words(expected))}")
                    count += 1
    return count


def verify_comparison(rows,doc):
    require(doc["source"]==scan.sources() and doc["arithmetic_cases"]==35904,"source or scalar checks")
    require([r["mode"] for r in doc["runs"]]==list(order),"order changed")
    for item in doc["runs"]+doc["edges"]:
        scan.verify(item,rows)
    require([r["hi"] for r in doc["edges"]]==[1<<70,1<<88] and
            [r["mode"] for r in doc["edges"]]==["signed","wide"] and
            all(r["lo"]==r["hi"]-(1<<56) for r in doc["edges"]),"missing edge")
    reference = doc["runs"][0]
    for item in doc["runs"]:
        require((item["lo"],item["hi"])==(start,start+sample),"incorrect comparison interval")
        require(all(item[k]==reference[k] for k in ("powers","positions","hits")),"different work")
    seconds = {m:mean(x["interval_seconds"] for x in doc["runs"] if x["mode"]==m) for m in limits}
    return dict(powers=reference["powers"],seconds=seconds,ratio=seconds["signed"]/seconds["wide"],
                gmp_checks=sum(x["gmp_checks"] for x in doc["edges"]+doc["runs"]))


def compare(rows):
    require(not receipt.exists(),"already measured")
    data = dict(source=scan.sources(),edges=[],runs=[])
    with s.device() as (lock,out):
        data["arithmetic_cases"] = check_arithmetic(out,lock)
        data["binary"] = {mode:scan.build(mode,lock,out) for mode in limits}
        for mode,bits in limits.items():
            data["edges"].append(scan.execute(rows,mode,(1<<bits)-(1<<56),1<<bits,lock,out))
        for mode in order:
            data["runs"].append(scan.execute(rows,mode,start,start+sample,lock,out))
    data["summary"] = verify_comparison(rows,data)
    scan.save(receipt,data)


def report(rows):
    doc = json.loads(receipt.read_bytes())
    require(verify_comparison(rows,doc)==doc["summary"],"comparison hash mismatch")
    intervals,terminal = scan.history(rows)
    rejected = {}
    for item in intervals:
        for hit in item["hits"]:
            for m,f in hit["factors"].items():
                rejected.setdefault(m,[]).append(f)
    high = start+len(intervals)*span
    require(sum(r["positions"] for r in intervals)==s.union_size(rows,start,high),"coverage gap")
    return dict(comparison=doc["summary"],upper=high,parts=len(intervals),terminal_sha256=terminal,
                powers=sum(x["powers"] for x in intervals),
                gmp_checks=sum(x["gmp_checks"] for x in intervals),
                wall_seconds=sum(x["wall_seconds"] for x in intervals),
                hits=sum(len(x["hits"]) for x in intervals),factors=rejected,
                survivors=sorted(r["m"] for r in rows if str(r["m"]) not in rejected))


if __name__=="__main__":
    rows = scan.candidates()
    require(sys.argv[1:] in ([],["--compare"]),"use --compare for GPU comparison or no args for audit")
    if sys.argv[1:]:
        compare(rows)
    print(json.dumps(report(rows),indent=2))
