"""Audit both signed multiplier bands from the saved runs. Estimate new factor yield."""
from hashlib import sha256
from math import expm1, fsum, log, log2
from pathlib import Path
import gzip
import json
import re
import subprocess
import sys

folder = Path(__file__).resolve().parent
archive = folder.parent
project = Path.home()/"Projects/eff-prime-search"
sys.path.insert(0,str(project))
from rank_public_effort import pm1_model

p = 1000000007


def read(path):
    return json.loads(path.read_bytes())


def reproduce(path):
    return json.loads(subprocess.check_output([sys.executable,"-B",path]))


def verify_band(bits, test):
    work = archive/f"b{bits}"
    check = read(work/"check.json")
    full = read(work/"band.json")
    c = read(work/"controls.json")
    assert c == reproduce(work/"controls.py")
    assert full["hashes"] == check["hashes"]
    for f, digest in full["hashes"].items():
        path, = [d/f for d in (project,work,archive) if (d/f).is_file()]
        assert sha256(path.read_bytes()).hexdigest()==digest
    source = (project/"pm1_complement.cl").read_text()
    kernel = source[source.index("#define WIDTH"):source.index("// R=2^70")]
    kernel += (work/"signed.cl").read_text()+"\n"+source[source.index("// Reciprocal ="):]
    assert sha256(kernel.encode()).hexdigest()==check["kernel_sha256"]==full["kernel_sha256"]
    assert test["shader_sha256"]==full["hashes"]["signed.cl"] and test["bits"]==bits
    assert c["p"]==p and (c["b1"],c["b2"])==(b1,b2) and c["last_k"]<b1**2
    assert (c["first_k"],c["last_k"])==(((1<<(bits-1))-2)//(2*p)+1,((1<<bits)-2)//(2*p))
    assert not check["divisors"] and not full["divisors"]
    records = full["log"]
    known = [line for line in records if line.startswith("known ")]
    assert len(known)==len(c["controls"])
    for logline, control in zip(known,c["controls"]):
        assert logline.startswith(f"known p={control['p']} paired=1 blocks=7 ")
        assert list(map(int,re.findall(r" k=(\d+)",logline)))==[control["k"]]*7
    paired, = [line for line in records if line.startswith(f"paired p={p} ")]
    extra, = [line for line in records if line.startswith("exceptions ")]
    assert paired.endswith("hits=0") and " hits=0 " in extra
    a = dict(re.findall(r"(\w+)=(\S+)",paired))
    b = dict(re.findall(r"(\w+)=(\S+)",extra))
    assert int(a["blocks"])==c["paired"]["blocks"] and int(a["positions"])==c["paired"]["positions"]
    assert (int(b["count"]),int(b["sum"]))==(c["exceptions"]["powmod_count"],c["exceptions"]["sum_k"])
    assert int(a["powers"])+int(b["count"])==full["total_powers"]
    return dict(first=c["first_k"],last=c["last_k"],tested=full["total_powers"],
                seconds=full["wall_seconds"],sampled_gmp=full["division_checks"],
                exception_powers=int(b["count"]),exception_seconds=float(b["seconds"]),
                controls=len(known),hits=full["divisors"],
                billion_k_window_sieve_ratio=check["plain_seconds"]/check["paired_seconds"])


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    report, = read(archive/"effort-1000000007.json")["report"]["results"]
    assert report["exponent"]==p and report["no_factor_to_bits"]==67
    b1,b2 = report["Pm1_bound1"],report["Pm1_bound2"]
    prps = gzip.decompress((archive/"all-prp.csv.gz").read_bytes())
    assert sha256(prps).hexdigest()==read(archive/"coverage.json")["sources"]["all-prp.csv.gz"]["sha256"]
    record, = [line.split(",") for line in prps.decode().splitlines() if line.startswith(f"{p},")]
    assert record[3:8]==["7F7891AA9317B6E5","0","1","3",""]
    tests = read(folder/"reduction.json")
    assert tests==reproduce(folder/"verify_reduction.py")
    trials = [verify_band(i+69,test) for i,test in enumerate(tests)]
    assert trials[0]["last"]+1==trials[1]["first"]
    # For u=log2 q and B2 < k < B1^2, at most one prime can exceed B1.
    # In the Dickman semismoothness model, the remaining proportion is
    # log(log(k)/log(B2)). Apply this to the trial-factor rate du/u.
    model = pm1_model(archive.parents[2]/"prime-candidate-shortcut/20261215/pm1prob.c")
    def estimate(start,stop):
        a = log2(2*p)
        assert log2(b2)<start-a<stop-a<2*log2(b1)
        width = (stop-start)/8192
        centers = (start+(i+.5)*width for i in range(8192))
        rate = fsum(log((u-a)/log2(b2))*width/u for u in centers)
        # Cross-check against Prime95's quarter-bit P-1 survival model.
        second = log(stop/start)+log(model(p,start,b1,b2)/model(p,stop,b1,b2))
        assert abs(second-rate)<0.00005
        return dict(from_bits=start,to_bits=stop,probability=-expm1(-rate),
                    quarter_bit_probability=-expm1(-second))
    print(json.dumps(dict(p=p,prior_prp=record[3],b1=b1,b2=b2,trials=trials,
                          seconds=sum(t["seconds"] for t in trials),
                          powers=sum(t["tested"] for t in trials),
                          arithmetic_checks=sum(t["checks"] for t in tests),
                          factor_estimates=[estimate(70,x) for x in (71,72,77)]),indent=2))
