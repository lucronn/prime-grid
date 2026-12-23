"""Reassemble the new reduction with the original sieve, then audit each run."""
import fcntl
import hashlib
import json
from pathlib import Path
import re
from statistics import median
import subprocess
import sys
import tempfile
import time

here = Path(__file__).resolve().parent
project = Path.home()/"Projects/eff-prime-search"
sys.path.insert(0, str(here.parents[2]))
import idle_search

base = project/"pm1_complement.cl"
source = base.read_text()
headers = source[source.index("#define WIDTH"):source.index("// R=2^70")]
sieve = source[source.index("// Reciprocal ="):]
combined = headers + (here/"signed.cl").read_text() + "\n" + sieve
reference = json.loads((here/"controls.json").read_text())
p = reference["p"]


def require(ok, detail):
    if not ok:
        raise RuntimeError(detail)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(kernel, mode, lock):
    require(idle_search.available(), "requires AC power and 10 minutes idle")
    start = time.monotonic()
    with subprocess.Popen(["nice", "-n", "18", "./band", kernel,mode],cwd=here,
                          stdin=subprocess.DEVNULL,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,
                          pass_fds=(lock.fileno(),), text=True) as proc:
        try:
            while True:
                try:
                    text, _ = proc.communicate(timeout=0.5)
                    break
                except subprocess.TimeoutExpired:
                    require(time.monotonic()-start < 30 and idle_search.available(), "benchmark window ended")
        finally:
            if proc.poll() is None:
                proc.kill()
    elapsed = time.monotonic()-start
    if proc.returncode:
        print(text[-1000:])
        raise RuntimeError("GPU arithmetic or control failed")
    return dict(wall_seconds=elapsed,log=text.splitlines())


def parse(run, name):
    pattern = (rf"^{name} p=(\d+) paired=(\d+) blocks=(\d+) positions=(\d+) powers=(\d+) "
               r"seconds=(\S+) hits=(\d+)((?: k=\d+)*)$")
    rows=[]
    for line in run["log"]:
        match = re.fullmatch(pattern,line)
        if not match:
            continue
        exponent,paired,blocks,positions,powers = map(int,match.groups()[:5])
        ks = [int(k) for k in re.findall(r"k=(\d+)",match[8])]
        require(len(ks)==int(match[7]) and 0<powers<=positions, "wrong GPU row")
        require(all(pow(2,exponent,2*exponent*k+1)==1 for k in ks),"invalid divisor")
        rows.append(dict(exponent=exponent,paired=paired,blocks=blocks,positions=positions,
                         powers=powers,seconds=float(match[6]),hits=ks))
    return rows


def compare(kernel,lock):
    paired = {"old":[],"new":[]}
    for version in ("old","new","new","old"):
        trial = run(base if version=="old" else kernel, "compare",lock)
        rows = parse(trial,"compare")
        require(len(rows)==4,"missing timing")
        paired[version].extend(rows)
    signatures = {(r["exponent"],r["blocks"],r["positions"],r["powers"],tuple(r["hits"]))
                  for a in paired.values() for r in a}
    require(len(signatures)==1 and signatures.pop()[0]==p,"inconsistent sieve or powers")
    medians = {name:median(r["seconds"] for r in rows) for name,rows in paired.items()}
    return dict(samples=paired,medians=medians,ratio=medians["old"]/medians["new"])


def validate(kernel,mode,lock):
    trial = run(kernel,mode,lock)
    rows = parse(trial,"known")
    require(len(rows)==len(reference["controls"])==7,"wrong control count")
    for row, expected in zip(rows,reference["controls"]):
        require(row["exponent"]==expected["p"] and row["hits"]==[expected["k"]]*7,"failed control")
    text="\n".join(trial["log"])
    first=reference["first_k"]
    last=reference["last_k"]
    require(f"interval first={first} last={last}" in text,"invalid range")
    count, total, checked, hits, seconds = re.findall(
        r"^exceptions count=(\d+) sum=(\d+) checked=(\d+) hits=(\d+) seconds=(\S+)$",text,re.M)[0]
    expected=reference["exceptions"]
    require(int(count)==expected["powmod_count"] and int(total)==expected["sum_k"] and int(checked)>5000,
            "wrong exceptions")
    candidates = [int(k) for k in re.findall(r"^factor k=(\d+)$",text,re.M)]
    require(len(candidates)==int(hits),"unreported exception")
    paired, = parse(trial,"paired")
    require(paired["exponent"]==p and paired["paired"]==1, "incorrect target")
    if mode=="band":
        for key in ("positions","blocks"):
            require(paired[key]==reference["paired"][key],"wheel schedule mismatch")
        candidates.extend(paired["hits"])
        trial.update(total_powers=paired["powers"]+int(count))
    else:
        plain, = parse(trial,"plain")
        require(plain["exponent"]==p and plain["paired"]==0 and
                set(paired["hits"]).issubset(plain["hits"]), "paired/plain mismatch")
        candidates.extend(plain["hits"])
        trial.update(paired_seconds=paired["seconds"],plain_seconds=plain["seconds"],
                     paired_powers=paired["powers"],plain_powers=plain["powers"])
    require(all(first<=k<=last and pow(2,p,2*p*k+1)==1 for k in candidates),"wrong factor")
    trial.update(division_checks=sum(r["powers"] for r in rows+parse(trial,"sample"))+int(checked),
                 divisors=[str(2*p*k+1) for k in sorted(set(candidates))])
    return trial


if __name__=="__main__":
    if len(sys.argv)!=2 or sys.argv[1] not in ("check","compare","band"):
        raise SystemExit("specify check, compare or band")
    mode=sys.argv[1]
    require(json.loads(subprocess.check_output([sys.executable,"-B",here/"controls.py"]))==reference,
            "controls changed")
    paths=[here/n for n in ("signed.cl","band.cpp","band","controls.py","controls.json","verify.py","extend.py")]
    paths += [base,project/"pm1_complement.cpp",here.parent/"effort-1000000007.json"]
    hashes = {f.name:digest(f) for f in paths}
    if mode=="band":
        require(json.loads((here/"check.json").read_text())["hashes"]==hashes, "run control first")
    with (idle_search.production/"worker.lock").open("a+") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        with tempfile.TemporaryDirectory(dir=here) as tmp:
            kernel=Path(tmp)/"combined.cl"
            kernel.write_text(combined)
            record=compare(kernel,lock) if mode=="compare" else validate(kernel,mode,lock)
    print({k:v for k,v in record.items() if k not in ("samples","log")})
    for line in record.get("log",[])[5:]:
        print(line)
    record.update(hashes=hashes,mode=mode,kernel_sha256=hashlib.sha256(combined.encode()).hexdigest())
    (here/f"{mode}.json").write_text(json.dumps(record,indent=2)+"\n")
