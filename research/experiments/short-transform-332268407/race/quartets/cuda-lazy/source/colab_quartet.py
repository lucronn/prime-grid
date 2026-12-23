"""Bounded T4 arithmetic test for the smallest surviving four-factor base."""
import base64
import fcntl
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import signal
from statistics import mean, median
import subprocess
import sys
import time
import traceback
import uuid

FILES = ("quartet_bench.cu", "quartet_validate.cpp", "quartet_carry.cuh", "colab_quartet.py")
SOURCE = Path(__file__).resolve().parent
LAZY = sys.argv[1:] in (["--lazy"], ["--run-lazy"]) or (
    sys.argv[1:2] == ["--remote"] and (SOURCE/"quartet_lazy.cuh").is_file())
if LAZY:
    FILES += ("quartet_lazy.cuh", "quartet_lazy_validate.cpp", "quartet_lazy_carry.cuh")
NAME = "eff-quartet-arithmetic"
RATE = 1.32
SECONDS = 390


def hashes(directory=SOURCE):
    return {name: hashlib.sha256((directory/name).read_bytes()).hexdigest() for name in FILES}


def remote_run(deadline):
    def run(cmd, filename, seconds):
        with Path(filename).open("ab") as f:
            subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, check=True,
                           timeout=max(1, min(seconds, deadline-time.time()-10)))

    start = time.monotonic()
    compiler = next(c for c in ("g++-13", "g++-12", "g++-11", "g++") if shutil.which(c))
    include = []
    libraries = ["-lgmpxx", "-lgmp"]
    if not Path("/usr/include/gmpxx.h").exists():
        run(["apt-get", "download", "libgmp-dev", "libgmpxx4ldbl"], "build.log", 35)
        for deb in Path().glob("*.deb"):
            run(["dpkg-deb", "-x", str(deb), "."], "build.log", 10)
        include = ["-Iusr/include", "-Iusr/include/x86_64-linux-gnu"]
        libraries = ["usr/lib/x86_64-linux-gnu/libgmpxx.a", "usr/lib/x86_64-linux-gnu/libgmp.a"]
    run([compiler, "-std=c++17", "-O3", *include, "-c", "quartet_validate.cpp", "-o", "check.o"],
        "build.log", 30)
    extra = []
    if LAZY:
        run([compiler, "-std=c++17", "-O3", "-c", "quartet_lazy_validate.cpp", "-o", "equivalent.o"],
            "build.log", 30)
        extra = ["-DQUARTET_LAZY", "equivalent.o"]
    run(["nvcc", "-ccbin", compiler, "-std=c++17", "-O3", "-arch=sm_75", "-Xptxas=-v",
         "quartet_bench.cu", "check.o", *extra, *libraries, "-o", "quartet"], "build.log", 75)
    built = time.monotonic()
    run(["./quartet"], "test.log", 160)
    return dict(source=hashes(), compiler=compiler, build_seconds=built-start,
                runtime_seconds=time.monotonic()-built, log=Path("test.log").read_text(),
                resources=Path("build.log").read_text()[-8000:])


def remote_entry(deadline):
    try:
        report = remote_run(deadline)
    except Exception:
        report = dict(error=traceback.format_exc()[-1200:])
        for name in ("build.log", "test.log"):
            if Path(name).exists():
                report[name] = Path(name).read_text(errors="replace")[-1500:]
    Path("result.tmp").write_text(json.dumps(report))
    os.replace("result.tmp", "result.json")


def compare_lazy(log, root):
    prefix = json.loads((root/"proof-prefix/prefix.json").read_bytes())
    screening = json.loads((root/"bounded-comparison.json").read_bytes())
    odds = json.loads((root/"odds/result.json").read_bytes())
    checks = [line for line in log if line.startswith("PASS ")]
    if checks != ["PASS agreement 27", "PASS agreement 28", "PASS GMP",
                  "PASS agreement 92", "PASS agreement 412", "PASS agreement 796"]:
        raise ValueError("missing arithmetic checks")
    records = {}
    for label in ("MIXED", "PLAIN"):
        rows = [line.split()[1:] for line in log if line.startswith(label+" ")]
        if [int(row[0]) for row in rows] != list(range(6)) or any(len(row) != 4 for row in rows):
            raise ValueError("missing or repeated timing")
        records[label] = [list(map(float, row[1:])) for row in rows]
        if not all(0 < v < 500 for row in records[label] for v in row):
            raise ValueError("invalid timing")
    steps = prefix["steps"]
    best = screening["best"]
    overhead = best["equivalent_squares"]-best["survive"]*steps
    result = {}
    for i, name in enumerate(("reference", "signed", "shoup")):
        mixed = [r[i] for r in records["MIXED"]]
        plain = [r[i] for r in records["PLAIN"]]
        total = mean(mixed)*prefix["mixed"]+mean(plain)*prefix["plain"]
        cost = total*best["survive"] + overhead*mean(mixed)
        result[name] = dict(mixed_ms=mean(mixed), plain_ms=mean(plain),
                            mixed_median_ms=median(mixed), plain_median_ms=median(plain),
                            average_ms=total/steps, full_days=total/86400000,
                            modeled_days_at_44=cost/86400000,
                            relative_time=cost/(odds["uniform_ms_at_44"]*best["equivalent_squares"]))
    return result


def analyse(report, root):
    if report.get("source") != hashes() and (LAZY or report["source"] != hashes(root/"cuda-fold/source")):
        raise ValueError("source digest differs")
    lines = report["log"].splitlines()
    if LAZY:
        return compare_lazy(lines,root)
    passes = [s for s in lines if s.startswith("PASS")]
    if passes != ["PASS prefix 27 28", "PASS dense 92", "PASS matched baseline", "PASS repeated 92"]:
        raise ValueError("incomplete GPU checks")
    times, = [s.split()[1:] for s in lines if s.startswith("MS ")]
    baseline, = [s.split()[1:] for s in lines if s.startswith("REFERENCE ")]
    profile, = [s.split()[1:] for s in lines if s.startswith("PROFILE ")]
    a, b, c, d = map(float, times)
    if len(profile) != 4 or not all(0 < float(x) < 500 for x in times+profile+baseline):
        raise ValueError("unexpected timing")
    prefix = json.loads((root/"proof-prefix/prefix.json").read_bytes())
    estimates = json.loads((root/"bounded-comparison.json").read_bytes())
    if (prefix["B"] != 713374297265545983033344 or prefix["L"] != 1 << 22
            or prefix["steps"] != estimates["minimum_long_steps"]):
        raise ValueError("mismatched candidate")
    mixed, plain = (a+d)/2, (b+c)/2
    total_ms = mixed*prefix["mixed"] + plain*prefix["plain"]
    ma, pa, pb, mb = map(float,baseline)
    original_ms = ((ma+mb)*prefix["mixed"] + (pa+pb)*prefix["plain"])/2
    average = total_ms/prefix["steps"]
    screening = estimates["best"]["equivalent_squares"] - estimates["best"]["survive"]*prefix["steps"]
    cost = screening*mixed + total_ms*estimates["best"]["survive"]
    break_even = estimates["break_even_ms"]*estimates["best"]["equivalent_squares"]
    return dict(mixed_ms=mixed, plain_ms=plain, average_ms=average,
                baseline_ms=original_ms/prefix["steps"], ratio=original_ms/total_ms,
                stages_ms=dict(zip(("forward", "middle", "inverse", "carry"),map(float,profile))),
                full_days=total_ms/86400000, modeled_days=cost/86400000,
                break_even_days=break_even/86400000, speed_needed=cost/break_even)


def test(client, active, reserve):
    cutoff = active["deadline"]-reserve
    if time.time()+115 > cutoff:
        raise TimeoutError("insufficient lease for full-size validation")
    payload = {name: base64.b64encode(gzip.compress((SOURCE/name).read_bytes())).decode() for name in FILES}
    keep = client.prefix(active) + f"""
os.kill(int((folder/'armed').read_text()),0)
(folder/'lease.tmp').write_text(str(min({cutoff!r},time.time()+70)))
os.replace(folder/'lease.tmp', folder/'lease')
"""
    start = keep + f"""
import gzip
for name, data in {payload!r}.items():
    (folder/name).write_bytes(gzip.decompress(base64.b64decode(data)))
with (folder/'run.log').open('wb') as log:
    proc = subprocess.Popen([sys.executable,'colab_quartet.py','--remote',{str(cutoff)!r}],
                            cwd=folder,stdin=subprocess.DEVNULL,stdout=log,stderr=log,
                            start_new_session=True,close_fds=True)
print('START',proc.pid)
"""
    if "START " not in client.remote(active, start, 30):
        raise RuntimeError("remote execution unconfirmed")
    query = keep + """
if (folder/'result.json').exists():
    print('RESULT '+(folder/'result.json').read_text())
elif (folder/'test.log').exists():
    print('TEST '+(folder/'test.log').read_text()[-300:])
elif (folder/'run.log').stat().st_size:
    print('FAIL '+(folder/'run.log').read_text()[-400:])
else:
    print('BUILD')
"""
    previous = None
    while time.time()+12 < cutoff:
        data = client.remote(active, query, 22)
        for line in data.splitlines():
            if line.startswith("RESULT "):
                return json.loads(line[7:])
            if line.startswith("FAIL "):
                raise RuntimeError(data[-500:])
        if data != previous:
            print(data.strip(),flush=True)
            previous = data
        time.sleep(5)
    raise TimeoutError("arithmetic deadline")


def main():
    import colab_tf_band as transport
    from colab_prp import HARDWARE, WORK, require
    root = WORK/"race/quartets"
    folder = root/("cuda-lazy" if LAZY else "cuda-fold")
    report = folder/"report.json"
    budget = folder/"budget.json"
    transport.RATE_CEILING = RATE
    if sys.argv[1:] not in (["--run"], ["--run-lazy"]):
        if sys.argv[1:] not in ([], ["--lazy"]):
            raise SystemExit("use --run or --run-lazy to execute a benchmark")
        print(analyse(json.loads(report.read_bytes()),root))
        return
    folder.mkdir(mode=0o700, exist_ok=True)
    with (folder/"lock").open("a+") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        client = transport.Colab(NAME,"T4")
        if budget.exists():
            previous = json.loads(budget.read_bytes())
            if previous["active"]:
                transport.release(client,previous,budget)
            raise SystemExit("allocation already ended")
        require(not report.exists(), "previous report present")
        require(hashes()["quartet_carry.cuh"] == json.loads(
            (root/"carry-lab/fold.json").read_bytes())["source"], "unverified carry")
        if LAZY:
            require(hashes()["quartet_lazy_carry.cuh"] == json.loads(
                (root/"lazy-carry/result.json").read_bytes())["source"], "unverified lazy carry")
            require(hashes()["quartet_lazy.cuh"] == json.loads(
                (root/"host-lazy.json").read_bytes())["source"], "unverified lazy transform")
        meter = client.meter()
        require(transport.idle(meter) and meter["balance"] > RATE*SECONDS/3600, "Colab unavailable")
        start = time.time()
        active = dict(notebook=str(uuid.uuid4()), started=start, deadline=start+SECONDS,
                      initial_meter=meter, gpu="T4", source=hashes())
        ledger = dict(active=active, initial_balance=meter["balance"], elapsed_estimate=0, metered=0, history=[])
        transport.save(budget,ledger)
        try:
            os.environ["COLAB_CLI_REQUEST_TIMEOUT"] = "125"
            try:
                active["endpoint"] = client.create(active)
            finally:
                os.environ["COLAB_CLI_REQUEST_TIMEOUT"] = "9"
            transport.save(budget,ledger)
            current = client.meter()
            active["peak_rate"] = current["rate"]
            transport.save(budget,ledger)
            require(current["count"] == 1 and current["endpoints"] == [active["endpoint"]]
                    and 0 < current["rate"] <= RATE, "unexpected allocation")
            client.arm(active,*HARDWARE["T4"])
            print("Bounded T4 benchmark started", flush=True)
            data = test(client,active,transport.RELEASE_RESERVE)
            transport.save(report,data)
        finally:
            transport.release(client,ledger,budget)
            print("Released",ledger["history"][-1]["release_meter"],flush=True)
    if "error" in data:
        raise RuntimeError(str(data)[-2000:])
    result = analyse(data,root)
    transport.save(folder/"summary.json",result)
    print(result)


if __name__ == "__main__":
    if sys.argv[1:2] == ["--remote"]:
        remote_entry(float(sys.argv[2]))
    else:
        for sig in (signal.SIGTERM, signal.SIGHUP):
            signal.signal(sig, lambda *_: sys.exit(128))
        main()
