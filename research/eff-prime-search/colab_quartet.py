"""Bounded T4 screens and arithmetic benchmarks for four-factor bases."""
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
SURVIVOR = sys.argv[1:] in (["--survivor"], ["--run-survivor"]) or (
    sys.argv[1:2] == ["--remote"] and (SOURCE/"quartet_schedule.h").is_file())
ODD = 82375531
LAZY = SURVIVOR or sys.argv[1:] in (["--lazy"], ["--run-lazy"]) or (
    sys.argv[1:2] == ["--remote"] and (SOURCE/"quartet_lazy.cuh").is_file())
if LAZY:
    FILES += ("quartet_lazy.cuh", "quartet_lazy_validate.cpp", "quartet_lazy_carry.cuh")
if SURVIVOR:
    FILES += ("quartet_radix.h", "quartet_schedule.h")
NEXT = sys.argv[1:] in (["--next"], ["--run-next"])
TF = NEXT or sys.argv[1:] in (["--tf"], ["--run-tf"]) or (
    sys.argv[1:2] == ["--remote"] and (SOURCE/"quartet_tf.cu").is_file())
if TF:
    FILES = ("quartet_tf.cu", "quartet_tf_power.cuh", "colab_quartet.py")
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
    if TF:
        run(["nvcc", "-ccbin", compiler, "-std=c++17", "-O3", "-arch=sm_75", "-Xptxas=-v",
             "quartet_tf.cu", "-o", "factor"], "build.log", 45)
        built = time.monotonic()
        seconds = min(185, int(deadline-time.time())-20)
        run(["./factor", str(seconds)], "test.log", 195)
        return dict(source=hashes(), compiler=compiler, build_seconds=built-start,
                    runtime_seconds=time.monotonic()-built, log=Path("test.log").read_text(),
                    resources=Path("build.log").read_text()[-4000:])
    include = []
    libraries = ["-lgmpxx", "-lgmp"]
    if not Path("/usr/include/gmpxx.h").exists():
        run(["apt-get", "download", "libgmp-dev", "libgmpxx4ldbl"], "build.log", 35)
        for deb in Path().glob("*.deb"):
            run(["dpkg-deb", "-x", str(deb), "."], "build.log", 10)
        include = ["-Iusr/include", "-Iusr/include/x86_64-linux-gnu"]
        libraries = ["usr/lib/x86_64-linux-gnu/libgmpxx.a", "usr/lib/x86_64-linux-gnu/libgmp.a"]
    flags = [f"-DQUARTET_ODD={ODD}"] if SURVIVOR else []
    run([compiler, "-std=c++17", "-O3", *flags, *include, "-c", "quartet_validate.cpp", "-o", "check.o"],
        "build.log", 30)
    extra = []
    if LAZY:
        run([compiler, "-std=c++17", "-O3", *flags, "-c", "quartet_lazy_validate.cpp", "-o", "equivalent.o"],
            "build.log", 30)
        extra = ["-DQUARTET_LAZY", "equivalent.o"]
    run(["nvcc", "-ccbin", compiler, "-std=c++17", "-O3", "-arch=sm_75", "-Xptxas=-v",
         *flags, "quartet_bench.cu", "check.o", *extra, *libraries, "-o", "quartet"], "build.log", 75)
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


def survivor_prefix(root):
    report = json.loads((root/"tf/next/report.json").read_bytes())
    source = root/"tf/next/source"
    for filename in ("quartet_tf.cu", "quartet_tf_power.cuh", "colab_quartet.py"):
        if hashlib.sha256((source/filename).read_bytes()).hexdigest() != report["source"][filename]:
            raise ValueError("screen archive differs")
    screen = verify_next(report["log"].splitlines(), root)
    if screen != json.loads((root/"tf/next/summary.json").read_bytes()):
        raise ValueError("screen replay differs")
    rank = screen["survivor"]
    candidate, = (c for c in screen["candidates"] if c["rank"] == rank)
    prefix = json.loads((root/"next-prefix/prefixes.json").read_bytes())[str(rank)]
    if (prefix["d"] != ODD or prefix["B"] != ODD<<53 or candidate["B"] != prefix["B"]
            or prefix["digits"] != candidate["digits"] or prefix["L"] != 1<<22
            or prefix["steps"] != prefix["mixed"]+prefix["plain"]
            or int(prefix["first"]+"".join(prefix["prefix"]),16) !=
            int(prefix["exponent_head_1024"],16) >> (1024-413)):
        raise ValueError("unverified benchmark candidate")
    return prefix


def proof_timings(log, prefix, modes):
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
    result = {}
    for i, name in enumerate(modes):
        mixed = [r[i] for r in records["MIXED"]]
        plain = [r[i] for r in records["PLAIN"]]
        total = mean(mixed)*prefix["mixed"]+mean(plain)*prefix["plain"]
        result[name] = dict(mixed_ms=mean(mixed), plain_ms=mean(plain),
                            mixed_median_ms=median(mixed), plain_median_ms=median(plain),
                            average_ms=total/steps, full_days=total/86400000)
    return result


def compare_lazy(log, root):
    if SURVIVOR:
        prefix = survivor_prefix(root)
        expected = " ".join(["SCHEDULE", str(ODD), prefix["first"], *prefix["prefix"]])
        if log[0] != expected:
            raise ValueError("wrong proof schedule")
        return proof_timings(log, prefix, ("shoup", "paired", "relaxed"))

    prefix = json.loads((root/"proof-prefix/prefix.json").read_bytes())
    best = json.loads((root/"bounded-comparison.json").read_bytes())["best"]
    odds = json.loads((root/"odds/result.json").read_bytes())
    result = proof_timings(log, prefix, ("reference", "signed", "shoup"))
    overhead = best["equivalent_squares"]-best["survive"]*prefix["steps"]
    for row in result.values():
        total = row["mixed_ms"]*prefix["mixed"] + row["plain_ms"]*prefix["plain"]
        cost = total*best["survive"] + overhead*row["mixed_ms"]
        row.update(modeled_days_at_44=cost/86400000,
                   relative_time=cost/(odds["uniform_ms_at_44"]*best["equivalent_squares"]))
    return result


def verify_tf(lines, root):
    previous = json.loads((root/"odds/result.json").read_bytes())["quartets"]
    b = previous["smallest_survivor"]["B"]
    if b != 79200457 << 53 or previous["trial_primes"] != 400941 or lines[0] != "CONTROLS 10":
        raise ValueError("missing prior range or positive controls")
    comparisons = [line.split() for line in lines[1:3]]
    if (len(comparisons) != 2 or comparisons[0][1:3] != comparisons[1][1:3]
            or any(len(row) != 5 or row[0] != "COMPARE" or not 0 < int(row[2]) < int(row[1])
                   or not 0 < float(row[3]) < 60 or not 0 < float(row[4]) < 60 for row in comparisons)):
        raise ValueError("comparison mismatch")
    end = 1 << 23
    checked, powers, seconds = 0, 0, 0.0
    for line in lines[3:-1]:
        name, start, stop, count, sample, elapsed = line.split()
        if (name != "BAND" or int(start) != end or int(stop) != 2*end
                or not 0 < int(count) <= end or not 0 < int(sample) <= 3*8192
                or not 0 < float(elapsed) < 195):
            raise ValueError("invalid trial interval")
        end *= 2
        checked += int(sample)
        powers += int(count)
        seconds += float(elapsed)
    summary = dict(B=b, previous_bits=46, completed_bits=end.bit_length()+22,
                   interval_width=end-(1<<23), powers=powers, checked=checked, seconds=seconds,
                   jacobi_speedup=sum(float(t[3]) for t in comparisons)/sum(float(t[4]) for t in comparisons))
    if lines[-1].startswith("FACTOR "):
        k = int(lines[-1].split()[1])
        q = (k<<23)+1
        if not end <= k < 2*end or pow(b,1<<22,q) != q-1:
            raise ValueError("invalid candidate divisor")
        return dict(**summary, factor=q)
    if lines[-1] != "PASS 61" or end != 1<<38:
        raise ValueError("incomplete sieve")
    return summary


def next_candidates(root):
    from gfn_quartets import axes, candidate
    previous = json.loads((root/"odds/result.json").read_bytes())["quartets"]
    values = axes()
    if (previous["axes"] != values[:16] or previous["candidates"] != 1820 or
            previous["trial_primes"] != 400941 or previous["final"] != 1148):
        raise ValueError("unexpected 46-bit ledger")
    with gzip.open(root/"through44-factors.u32le.gz", "rb") as f:
        factors = f.read(1820*4)
    if len(factors) != 1820*4:
        raise ValueError("short 44-bit ledger")
    cases = {}
    for rank in (8, 331, 49, 1366, 1004, 224, 109):
        item = candidate(values, rank)
        if (factors[4*rank:4*rank+4] != bytes(4) or str(rank) in previous["new_exclusions"]
                or item["B"] & ((1<<54)-1) != 1<<53):
            raise ValueError("invalid starting candidate")
        cases[rank] = dict(**item, completed_bits=46, checked=0, powers=0)
    return cases


def verify_next(lines, root):
    return verify_bands(lines, next_candidates(root))


def verify_bands(lines, candidates):
    cases = {rank: dict(candidate) for rank, candidate in candidates.items()}
    if lines[0] != "CONTROLS 11":
        raise ValueError("missing positive controls")
    timing = [line.split() for line in lines[1:3]]
    if (timing[0][1] != timing[1][1] or any(len(row) != 4 or row[0] != "COMPARE"
            or not 0 < int(row[1]) < 7<<27 or not all(0 < float(x) < 60 for x in row[2:])
            for row in timing)):
        raise ValueError("invalid comparison")
    speedup = sum(float(t[2]) for t in timing)/sum(float(t[3]) for t in timing)
    if lines[3] != ("SHARED" if speedup > 1 else "SEPARATE"):
        raise ValueError("wrong sieve selected")
    rows = iter(lines[4:-1])
    seconds = 0
    for line in rows:
        live = [r for r,c in cases.items() if "factor" not in c]
        bits = cases[live[0]]["completed_bits"]
        group = live if bits < 57 else live[:1]
        tag, start, stop, elapsed = line.split()
        lo, hi = int(start), int(stop)
        if (tag != "BAND" or lo != 1<<(bits-23) or hi != 2*lo or bits >= 61
                or not 0 < float(elapsed) < 195):
            raise ValueError("noncontiguous band")
        seconds += float(elapsed)
        for rank in group:
            tag, *fields = next(rows).split()
            index, odd, powers, checked, k = map(int, fields)
            entry = cases[rank]
            if (tag != "BASE" or rank != index or odd<<53 != entry["B"]
                    or entry["completed_bits"] != bits or not 0 < powers <= lo
                    or not 0 < checked <= 3*8192):
                raise ValueError("mismatched trial division")
            entry["checked"] += checked
            entry["powers"] += powers
            if k:
                q = (k<<23)+1
                if not lo <= k < hi or pow(entry["B"],1<<22,q) != q-1:
                    raise ValueError("incorrect factor")
                entry["factor"] = q
            else:
                entry["completed_bits"] += 1
    survivor = next((r for r,c in cases.items() if c["completed_bits"] == 61), None)
    expected = f"PASS {survivor} 61" if survivor is not None else (
        "EXHAUSTED" if all("factor" in c for c in cases.values()) else "LIMIT")
    if lines[-1] != expected:
        raise ValueError("incorrect terminal state")
    return dict(shared_speedup=speedup, seconds=seconds, survivor=survivor,
                candidates=list(cases.values()))


def experiment():
    if TF:
        return "tf/next" if NEXT else "tf/cuda"
    if SURVIVOR:
        return "cuda-next"
    return "cuda-lazy" if LAZY else "cuda-fold"


def analyse(report, root):
    if report.get("source") != hashes():
        archive = root/experiment()/"source"
        if report.get("source") != hashes(archive):
            raise ValueError("source digest differs")
    lines = report["log"].splitlines()
    if NEXT:
        return verify_next(lines,root)
    if TF:
        return verify_tf(lines,root)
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


def test(client, active, reserve, source):
    cutoff = active["deadline"]-reserve
    if time.time()+115 > cutoff:
        raise TimeoutError("insufficient lease for full-size validation")
    payload = {name: base64.b64encode(gzip.compress((source/name).read_bytes())).decode() for name in FILES}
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
    folder = root/experiment()
    report = folder/"report.json"
    budget = folder/"budget.json"
    transport.RATE_CEILING = RATE
    if sys.argv[1:] not in (["--run"], ["--run-lazy"], ["--run-tf"], ["--run-next"], ["--run-survivor"]):
        if sys.argv[1:] not in ([], ["--lazy"], ["--tf"], ["--next"], ["--survivor"]):
            raise SystemExit("use --run-survivor for the screened candidate benchmark")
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
        # Earlier reports use their own kernel, driver and output format.
        source = SOURCE if NEXT or SURVIVOR else folder/"source"
        digests = hashes(source)
        if TF:
            if NEXT:
                next_candidates(root)
            require(digests["quartet_tf_power.cuh"] == json.loads(
                (root/"tf/power-lab/result.json").read_bytes())["source"], "unverified power")
        elif SURVIVOR:
            survivor_prefix(root)
            evidence = json.loads((root/"next-carry/validation.json").read_bytes())
            for name in ("quartet_carry.cuh", "quartet_lazy_carry.cuh", "quartet_radix.h"):
                require(digests[name] == evidence["files"][name], "unverified carry constants")
            checked = json.loads((root/"host-next.json").read_bytes())
            require(digests["quartet_lazy.cuh"] == checked["source"]
                    and digests["quartet_schedule.h"] == checked["schedule"],
                    "unverified transform or proof prefix")
        else:
            require(digests["quartet_carry.cuh"] == json.loads(
                (root/"carry-lab/fold.json").read_bytes())["source"], "unverified carry")
            if LAZY:
                require(digests["quartet_lazy_carry.cuh"] == json.loads(
                    (root/"lazy-carry/result.json").read_bytes())["source"], "unverified lazy carry")
                require(digests["quartet_lazy.cuh"] == json.loads(
                    (root/"host-lazy.json").read_bytes())["source"], "unverified lazy transform")
        meter = client.meter()
        require(transport.idle(meter) and meter["balance"] > RATE*SECONDS/3600, "Colab unavailable")
        start = time.time()
        active = dict(notebook=str(uuid.uuid4()), started=start, deadline=start+SECONDS,
                      initial_meter=meter, gpu="T4", source=digests)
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
            data = test(client,active,transport.RELEASE_RESERVE,source)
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
