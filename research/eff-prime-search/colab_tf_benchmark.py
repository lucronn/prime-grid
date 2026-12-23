"""Bounded stock NVIDIA trial factoring of M344700023 for 2^80 <= q < 2^81.

In a notebook: import colab_tf_benchmark as tf; receipt = tf.run()
To resume in a fresh runtime: tf.run(checkpoint=receipt["checkpoint"])
"""
from contextlib import contextmanager
from datetime import datetime, timezone
from pathlib import Path
import fcntl
import hashlib
import io
import json
import math
import os
import re
import signal
import subprocess
import tempfile
import time
import urllib.request
import zipfile
import zlib

P, LO, HI, MOD = 344700023, 80, 81, 4620
CHECKPOINT = f"M{P}_{LO}-{HI}_{MOD}.ckp"
LOW_K = ((1 << LO) - 2) // (2*P) + 1
HIGH_K = ((1 << HI) - 2) // (2*P)
CLASSES = [c for c in range(MOD) if (2*P*c+1) % 8 in (1,7) and math.gcd(2*P*c+1,1155) == 1]
RELEASE = "https://github.com/primesearch/mfaktc/releases/download/0.24.1/"
ASSETS = {
    "11.8.0": "90799f88529941aec1f4be8d4f78ddc82fb4e46a9dfb22ae7677909b7897417b",
    "12.0.1": "6e6e8a48b9d00c81543f80ee91de5b2dce5717cf6cc47837fff0e32f01b9b855",
    "12.8.2": "7be5c7d545af88bc75fde70f27e342c90633b7cf6f793c898edae839813d12e4",
}
# Nine known factors in the official release's short startup test (src/mfaktc.c).
CONTROLS = [(49635893,280164061095680036711), (51375383,713108825973682051703),
            (47644171,2357049767161724465927), (51038681,4131147257219509424207),
            (53076719,12843060680329859614601), (53123843,36244925482468841297209),
            (3321928703,1440487975220776246028713121), (3321931973,8237756571893033199432429761),
            (3321928619,38814612911305349835664385407)]


def parse_checkpoint(line):
    body, crc = line.strip().rsplit(" ",1)
    if crc != f"{zlib.crc32(body.encode()):08X}":
        raise ValueError("stock checkpoint CRC mismatch")
    pat = rf"M{P} {LO} {HI} {MOD} 0\.24: (\d+) (\d+) ([\d,]+) (\d+)"
    m = re.fullmatch(pat,body)
    if not m or int(m[1]) not in CLASSES:
        raise ValueError("wrong exponent, band, release or class in checkpoint")
    factors = [] if m[3]=="0" else [int(s) for s in m[3].split(",")]
    if len(factors) != int(m[2]) or any(q<=1 or q.bit_length()>96 or pow(2,P,q)!=1 for q in factors):
        raise ValueError("invalid factor in checkpoint")
    return CLASSES.index(int(m[1]))+1, int(m[4]), factors


def atomic(path, data):
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as tmp:
        tmp.write(data)
        tmp.flush()
        os.fsync(tmp.fileno())
    os.replace(tmp.name,path)


def install(root, cuda):
    basename = f"mfaktc-0.24.1-linux64-cuda{cuda}.zip"
    archive = root/basename
    if not archive.exists():
        req = urllib.request.Request(RELEASE+basename,headers={"User-Agent":"mfaktc-local-benchmark/1"})
        with urllib.request.urlopen(req,timeout=15) as r:
            atomic(archive,r.read())
    raw = archive.read_bytes()
    if hashlib.sha256(raw).hexdigest() != ASSETS[cuda]:
        raise ValueError("mfaktc release SHA-256 mismatch")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        atomic(root/"mfaktc", z.read("mfaktc"))
        (root/"mfaktc").chmod(0o700)
        cfg = z.read("mfaktc.ini").decode()
    for key,val in {"CheckpointDelay":"0","Checkpoints":"1","PrintMode":"0","StopAfterFactor":"2",
                    "Stages":"0","WorkFileAddDelay":"0","ProgressFormat":"CLASS %C %c %t %g"}.items():
        cfg,n = re.subn(rf"(?m)^{key}=.*$",key+"="+val,cfg)
        if n!=1:
            raise ValueError(f"unexpected release configuration for {key}")
    atomic(root/"mfaktc.ini",cfg.encode())


@contextmanager
def lock(root):
    root.mkdir(parents=True,exist_ok=True)
    with (root/"benchmark.lock").open("a") as fp:
        fcntl.flock(fp,fcntl.LOCK_EX|fcntl.LOCK_NB)
        yield fp.fileno()


def run(root="/content/eff-prime-mfaktc-80-81", seconds=25, checkpoint=None, hard_seconds=120):
    """seconds times the target phase; first SIGINT lets the current class finish."""
    if not 0 < seconds < hard_seconds or hard_seconds<15:
        raise ValueError("expected 0 < seconds < hard_seconds and at least 15 seconds total")
    root = Path(root).resolve()
    with lock(root) as lockfd:
        return _run(root,seconds,checkpoint,hard_seconds,lockfd)


def _run(root, seconds, checkpoint, hard_seconds, lockfd):
    query = ["nvidia-smi","-i","0","--query-gpu=name,driver_version,compute_cap","--format=csv,noheader"]
    device = subprocess.check_output(query,text=True,timeout=8).strip()
    gpu,driver,cc = (s.strip() for s in device.split(","))
    cuda = "12.8.2" if float(cc)>=10 else "12.0.1" if int(driver.split(".")[0])>=525 else "11.8.0"
    if len(CLASSES)!=960 or any(pow(2,p,q)!=1 for p,q in CONTROLS):
        raise AssertionError("independent startup-factor or class fixture failed")
    terminal = root/"terminal-result.json"
    if terminal.exists():
        return json.loads(terminal.read_text())
    cp = root/CHECKPOINT
    if checkpoint is not None:
        parse_checkpoint(checkpoint)
        if cp.exists() and checkpoint.strip()!=cp.read_text().strip():
            if parse_checkpoint(checkpoint)[0] > parse_checkpoint(cp.read_text())[0]:
                raise ValueError("supplied checkpoint is ahead of a different local save; use a fresh directory")
        if not cp.exists():
            atomic(cp,checkpoint.strip().encode())
    initial = cp.read_text().strip() if cp.exists() else None
    first,initial_ms,prior_factors = parse_checkpoint(initial) if initial else (0,0,[])
    if prior_factors:
        return {"verified_factors":prior_factors,"checkpoint":initial}
    install(root,cuda)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    log = root/f"native-{stamp}.log"
    stage_time = cut = None
    started = time.monotonic()
    with log.open("wb") as out:
        cmd=["stdbuf","-oL","-eL",str(root/"mfaktc"),"-v","2","-tf",str(P),str(LO),str(HI)]
        proc=subprocess.Popen(cmd,cwd=root,stdout=out,stderr=subprocess.STDOUT,stdin=subprocess.DEVNULL,pass_fds=(lockfd,))
        try:
            while proc.poll() is None:
                now=time.monotonic()
                if stage_time is None:
                    contents=log.read_text(errors="replace")
                    if f"Starting trial factoring M{P} from 2^{LO} to 2^{HI}" in contents:
                        stage_time=now
                if stage_time is not None and cut is None and now-stage_time>=seconds:
                    proc.send_signal(signal.SIGINT)
                    cut=now
                if now-started>=hard_seconds:
                    if cut is None:
                        proc.send_signal(signal.SIGINT)
                    else:
                        proc.send_signal(signal.SIGINT)
                    try:
                        proc.wait(timeout=3)
                    except subprocess.TimeoutExpired:
                        proc.kill()
                    break
                time.sleep(.2)
        finally:
            if proc.poll() is None:
                proc.send_signal(signal.SIGINT)
                try:
                    proc.wait(timeout=4)
                except subprocess.TimeoutExpired:
                    proc.kill()
            proc.wait()
    wall=time.monotonic()-started
    txt=log.read_text(errors="replace")
    simple=re.search(r"number of tests\s+(\d+)\s+successful tests\s+(\d+)",txt)
    if not simple or int(simple[1])<9 or simple[1]!=simple[2] or "self-test PASSED!" not in txt:
        raise RuntimeError("stock known-factor self-test failed or did not complete\n"+txt[-2400:])
    if initial and ("found a valid checkpoint file!" not in txt or
                    not re.search(r"last finished class was:\s*"+str(CLASSES[first-1])+r"\b",txt)):
        raise RuntimeError("stock client did not acknowledge the exact supplied checkpoint")
    kernel = re.search(r'Using GPU kernel "([^"]+)"',txt)
    if not kernel:
        raise RuntimeError("target GPU kernel not confirmed\n"+txt[-1750:])
    rowset=[int(n) for n in re.findall(rf"M{P} has a factor:\s*(\d+)",txt)]
    if any(q<=1 or q.bit_length()>96 or pow(2,P,q)!=1 for q in rowset):
        raise RuntimeError("stock reported a divisor that failed modular verification")
    end = cp.read_text().strip() if cp.exists() else None
    last,end_ms,saved_factors=parse_checkpoint(end) if end else (first,initial_ms,[])
    actual_ids = [int(m[1]) for m in re.finditer(r"(?m)^CLASS\s+(\d+)\s+\d+\s+",txt)]
    if not end and (rowset or last==first and first+len(actual_ids)==len(CLASSES)):
        if actual_ids!=CLASSES[first:first+len(actual_ids)]:
            raise RuntimeError("terminal native output has a class sequence mismatch")
        last=first+len(actual_ids)
    if not first<=last<=960 or actual_ids[:last-first]!=CLASSES[first:last]:
        raise RuntimeError(f"checkpoint and sequential native class output disagree: {actual_ids}, {first}, {last}")
    ids = CLASSES[first:last]
    entries=sum((HIGH_K-c)//MOD-(LOW_K-1-c)//MOD for c in ids)
    native_sec=(end_ms-initial_ms)/1000
    receipt={"exponent":P,"band":[LO,HI],"gpu":gpu,"driver":driver,"compute_capability":cc,
             "asset_sha256":ASSETS[cuda],"mfaktc":"0.24.1","kernel":kernel[1],"stock_known_factor_tests":int(simple[1]),
             "k_inclusive":[LOW_K,HIGH_K],"k_modulus":MOD,"new_classes":ids,"total_completed_classes":last,
             "total_admissible_classes":960,"new_in_band_class_entries":entries,"native_seconds":native_sec if end else None,
             "wall_seconds":wall,"requested_sample_seconds":seconds,"native_exit":proc.returncode,
             "estimated_full_band_hours":(native_sec/len(ids)*960/3600) if ids and native_sec>0 else None,
             "entries_per_native_second":entries/native_sec if native_sec>0 else None,
             "verified_factors":sorted(set(rowset+saved_factors)),"checkpoint":end,"native_log":str(log)}
    atomic(root/f"receipt-{stamp}.json",(json.dumps(receipt,indent=2)+"\n").encode())
    if receipt["verified_factors"] or last==960:
        atomic(terminal,json.dumps(receipt).encode())
    if not ids and not receipt["verified_factors"]:
        raise RuntimeError("no newly completed class within the bound; no work credited\n"+txt[-2000:])
    return receipt


if __name__=="__main__":
    print(json.dumps(run(),indent=2),flush=True)
