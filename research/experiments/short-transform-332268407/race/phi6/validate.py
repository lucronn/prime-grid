"""Check the exact reconstruction bound and the first crossings of the modulus."""
import fcntl
import json
from math import prod
import re
from criterion import family, require
from sieve import digest, guarded, here, idle_search

primes = [4076863487,4020240383,3963617279]
length = 4718592
radix = 1<<36
m = length*36


def bounds():
    # A coefficient is a sum of L pairs. Before the W wrap the product
    # coordinates are ac−bd and ad+bc+bd. After the wrap they are
    # −ad−bc−bd and ac+ad+bc. Both have at most three products.
    limit = radix//2 + (1<<24)
    maximum = 3*length*limit**2
    require(maximum*2<prod(primes) and maximum==3894910917946638336<<32,
            "insufficient centered CRT range")
    carry = (maximum+radix//2)//radix
    correction = (radix+2*carry)//radix
    require(2*correction<=limit-radix//2 and 2*carry+radix<1<<63 and correction<1<<31,
            "insufficient carry space")
    return dict(input_bound=limit,raw_bound=str(maximum),modulus_product=str(prod(primes)),
                first_carry=carry,second_carry=correction,output_bound=radix//2+2*correction)


def decode(raw):
    require(raw.startswith("DEVICE "), "missing GPU")
    lines = raw.splitlines()
    require([x for x in lines if x.startswith("PASS field ")]==
            [f"PASS field {q} 4096" for q in primes],"missing field test")
    steps = re.findall(r"^STEPS (\d+) (\d+) ([0-9.]+) ([0-9.]+) (\d+)$",raw,re.M)
    require([(int(i),int(n)) for i,n,g,w,f in steps]==
            [(0,1),(1,7),(8,8),(16,8),(24,2),(26,1),(27,1)],"incomplete chain")
    require(all(int(f)==0 and 0<float(g)<=float(w)+0.02 for i,n,g,w,f in steps),
            "out-of-range arithmetic or invalid timings")
    checks = re.findall(r"^PASS GMP (\d+) (\d+) ([0-9a-f]{64})$",raw,re.M)
    require([int(i) for i,n,h in checks]==[26,27,28] and
            all(0<int(n)<=m//4 for i,n,h in checks), "missing GMP reference")
    elapsed = sum(float(w)*int(n) for i,n,g,w,f in steps if int(i) in (8,16))/16
    return dict(device=lines[0][7:],sets_of_field_checks=4096*3,guard_flags=0,
                wall_ms_per_square_steps_8_to_24=elapsed,
                checks={i:dict(bytes=int(n),big_endian_sha256=h) for i,n,h in checks})


if __name__=="__main__":
    candidate = family()[0]
    require(candidate["m"]==m and m in json.loads((here/"through62.json").read_bytes())["survivors"],
            "target does not match screening")
    limits = bounds()
    files = ["measure.mm","field.metal","transform.metal","carry.metal","values.h","measure",
             "validate.py","sieve.py","criterion.py","through62.json"]
    before = {name:digest(here/name) for name in files}
    with (idle_search.production/"worker.lock").open("a+") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        raw,elapsed = guarded([here/"measure"],here,lock)
    print(raw,elapsed,flush=True)
    record = decode(raw)
    require(all(digest(here/name)==sha for name,sha in before.items()),"source changed")
    record.update(candidate=candidate,bounds=limits,raw=raw.splitlines(),seconds=elapsed,sha256=before)
    (here/"chain.json").write_text(json.dumps(record,indent=2)+"\n")
