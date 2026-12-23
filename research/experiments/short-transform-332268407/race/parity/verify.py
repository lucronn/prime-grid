"""Replay the 2,048-step comparison and a deliberately corrupt input."""
from pathlib import Path
import fcntl
import hashlib
import json
import re
import subprocess
import sys
import tempfile
import time

here = Path(__file__).resolve().parent
race = here.parent
sys.path.insert(0,str(race.parent))
import idle_search

work = race.parent/"idle-stream"
controls = json.loads((work/"gmp-control.json").read_bytes())["checks"]
prior = json.loads((race/"metal-replay/stream.json").read_bytes())
binary = here/"checked-8m"


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def require(ok,message):
    if not ok:
        raise RuntimeError(message)


def run(fault):
    with tempfile.TemporaryDirectory(dir=here) as tmp:
        dest = Path(tmp)
        for step in (15479,15543):
            for key,prefix in (("x",""),("d","product-")):
                src = work/f"gmp-{prefix}{step}.bin"
                require(digest(src)==controls[str(step)]["hashes"][key],"bad source")
                target = dest/(("segment-" if step==15479 else "gmp-")+prefix+str(step)+".bin")
                if fault and key=="d" and step==15479:
                    data = bytearray(src.read_bytes())
                    data[-1] ^= 1
                    target.write_bytes(data)
                else:
                    target.hardlink_to(src)
        log = here/("bad-pair.log" if fault else "stream.log")
        args = ["advance","portable","15479","2"] if fault else ["stream","15479","17527","gmp-control"]
        require(idle_search.available(),"Mac active or on battery")
        start = time.monotonic()
        with log.open("wb") as output, subprocess.Popen(["nice","-n","18",binary,dest,*args],
                cwd=dest,stdin=subprocess.DEVNULL,stdout=output,stderr=subprocess.STDOUT,
                pass_fds=(lock.fileno(),)) as proc:
            try:
                while proc.poll() is None:
                    try:
                        proc.wait(timeout=0.75)
                    except subprocess.TimeoutExpired:
                        require(time.monotonic()-start<60 and idle_search.available(),
                                "end of benchmark window")
            finally:
                if proc.poll() is None:
                    proc.kill()
        elapsed = time.monotonic()-start
        text = log.read_text()
        print(text[-420:],flush=True)
        result = dict(seconds=elapsed,log_sha256=digest(log),worker_sha256=digest(binary))
        if fault:
            require(proc.returncode!=0 and "mismatch in cumulative base-3 Gerbicz identity" in text
                    and not list(dest.glob("*15607*")),"bad pair accepted or unexpected failure")
            result["fault_rejected_before_save"] = True
        else:
            lines = [s for s in text.splitlines() if s.startswith("PASS ")]
            require(proc.returncode==0 and lines==["PASS restored residue","PASS restored Gerbicz product",
                    "PASS GMP residue","PASS GMP product","PASS cumulative base-3 Gerbicz identity",
                    "PASS checked segment 15479..17527"],"incomplete replay")
            counters = re.findall(r"PARITY corrections=(\d+) near_limit=(\d+)",text)
            require(len(counters)==1 and int(counters[0][0])>0 and counters[0][1]=="0","invalid counters")
            hashes = {key:digest(dest/f"segment-{prefix}17527.bin")
                      for key,prefix in (("x",""),("d","product-"))}
            require(hashes==prior["metal"]["hashes"]==prior["marin"]["hashes"],"endpoint mismatch")
            result.update(hashes=hashes,corrections=int(counters[0][0]),near_limit=0,
                          origin=15479,end=17527,previous_seconds=prior["metal"]["seconds"],
                          projected_days=elapsed/2048*332268407/86400)
        print(result,flush=True)
        log.with_suffix(".json").write_text(json.dumps(result,indent=2)+"\n")


with (idle_search.production/"worker.lock").open("a+") as lock:
    fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    if sys.argv[1:] not in (["replay"],["fault"]):
        raise SystemExit("expected replay or fault")
    run(sys.argv[1]=="fault")
