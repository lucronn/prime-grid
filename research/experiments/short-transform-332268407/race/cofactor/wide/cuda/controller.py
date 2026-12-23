"""One bounded CUDA benchmark with automatic Colab release, using the project's CLI transport."""
import base64
import fcntl
from hashlib import sha256
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import time
import uuid
import zlib

import prepare
from prepare import here, m, require

sys.path.insert(0,str(m.project))
import colab_tf_band as transport
from colab_prp import HARDWARE

runtime=180
interval_count=12
ceiling=1.32
name="eff-archive-1000000007"
ledger_file=here/"budget.json"
result_file=here/"result.json"


def bundle():
    files=prepare.files()
    files["remote.py"]=(here/"remote.py").read_text()
    return files


def hashes(files):
    return {k:sha256(v.encode()).hexdigest() for k,v in files.items()}


def encode(value):
    return base64.b64encode(zlib.compress(json.dumps(value).encode(),9)).decode("ascii")


def capture(client,active,files):
    stop=active["started"]+runtime
    prefix=client.prefix(active)+f"""
import zlib
os.kill(int((folder / "armed").read_text()),0)
(folder/"lease.tmp").write_text(str(min({stop!r},time.time()+65)))
(folder/"lease.tmp").replace(folder/"lease")
"""
    config=dict(sources=hashes(files),stop=stop)
    setup=prefix+f"""
data=json.loads(zlib.decompress(base64.b64decode({encode(files)!r})))
for filename,source in data.items():
    (folder/filename).write_text(source)
(folder/"config.json").write_text(json.dumps({config!r}))
with (folder/"driver.log").open("wb") as log:
    job=subprocess.Popen([sys.executable,"remote.py"],cwd=folder,stdin=subprocess.DEVNULL,
                         stdout=log,stderr=log,start_new_session=True,close_fds=True)
(folder/"started").write_text(str(job.pid))
print("STARTED",job.pid)
"""
    require(time.time()+45<stop,"insufficient time for CUDA")
    try:
        confirmation=client.remote(active,setup,32)
    except (subprocess.TimeoutExpired,ValueError):
        # The remote kernel can start the process before the CLI times out.
        # Ask that same runtime for its PID without submitting the work again.
        confirmation=client.remote(active,prefix+"""
if (folder/"started").exists():
    print("STARTED",(folder/"started").read_text())
""",16)
    require("STARTED" in confirmation,"start unconfirmed")
    query=prefix+"""
out=folder/"results.txt"
report=folder/"report.json"
info=dict(text=out.read_text() if out.is_file() else "",
          report=json.loads(report.read_bytes()) if report.is_file() else None)
print("DATA "+base64.b64encode(zlib.compress(json.dumps(info).encode())).decode())
"""
    prior=-1
    while time.time()+10<stop:
        time.sleep(3)
        try:
            status=client.remote(active,query,16)
        except (subprocess.TimeoutExpired,ValueError):
            if time.time()+21>=stop:
                break
            status=client.remote(active,query,16)
        packed,=[line[5:] for line in status.splitlines() if line.startswith("DATA ")]
        decoded=json.loads(zlib.decompress(base64.b64decode(packed)))
        portable=dict(**decoded,sources=config["sources"],timestamp=time.time())
        transport.save(result_file,portable)
        rows=decoded["text"].splitlines()
        complete=sum(line.startswith("done ") for line in rows)
        if complete!=prior:
            print("completed",complete,"of",interval_count,"intervals",flush=True)
            prior=complete
        if decoded["report"] is not None:
            result=decoded["report"]
            if "error" in result:
                print(result["error"],result.get("build_tail",""),rows[-3:],flush=True)
                raise RuntimeError("remote driver failed")
            require(result["digest"]==sha256(decoded["text"].encode()).hexdigest(),"transfer hash mismatch")
            print("CUDA computation",round(result["seconds"],3),"seconds",flush=True)
            return
    print("time limit reached, preserved finished intervals",flush=True)


def run(files):
    client=transport.Colab(name,"T4")
    transport.RATE_CEILING=ceiling
    if ledger_file.exists():
        prior=json.loads(ledger_file.read_bytes())
        if prior["active"]:
            transport.release(client,prior,ledger_file)
        print("Prior allocation closed. No second allocation.")
        return
    require(not result_file.exists(),"previous data already present")
    require(not list(prepare.wide.glob("slice-*.json")),"local coverage has moved")
    meter=client.meter()
    require(transport.idle(meter) and meter["balance"]>=1,"Colab busy or low balance")
    started=time.time()
    # The existing watchdog uses deadline - RELEASE_RESERVE as its stop time.
    active=dict(notebook=str(uuid.uuid4()),started=started,
                deadline=started+runtime+transport.RELEASE_RESERVE,
                initial_meter=meter,gpu="T4",sources=hashes(files))
    ledger=dict(active=active,initial_balance=meter["balance"],elapsed_estimate=0,metered=0,history=[])
    transport.save(ledger_file,ledger)
    try:
        os.environ["COLAB_CLI_REQUEST_TIMEOUT"]="90"
        try:
            active["endpoint"]=client.create(active)
        finally:
            os.environ["COLAB_CLI_REQUEST_TIMEOUT"]="9"
        transport.save(ledger_file,ledger)
        current=client.meter()
        active["peak_rate"]=current["rate"]
        transport.save(ledger_file,ledger)
        require(current["count"]==1 and current["endpoints"]==[active["endpoint"]]
                and 0<current["rate"]<=ceiling,"unexpected rate or runtime")
        client.arm(active,*HARDWARE["T4"])
        print("T4 armed at",current["rate"],"units/hour",flush=True)
        capture(client,active,files)
    finally:
        transport.release(client,ledger,ledger_file)
        release=ledger["history"][-1]["release_meter"]
        print("Released, assignments",release["count"],"rate",release["rate"],
              "unit estimate",round(ledger["elapsed_estimate"],5),flush=True)


if __name__=="__main__":
    os.umask(0o077)
    for sig in (signal.SIGTERM,signal.SIGHUP):
        signal.signal(sig,lambda *_:sys.exit(128))
    files=bundle()
    if sys.argv[1:]==["--run"]:
        with (here/"colab.lock").open("a+") as lock:
            fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
            run(files)
    else:
        print(len(files),"sources",len(encode(files)),"encoded bytes",runtime,"seconds")
