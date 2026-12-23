"""Supervised T4 component experiment for eight-way M19 correction at p=371326717."""

import argparse
import base64
import hashlib
import json
import math
from pathlib import Path
import shutil
import signal
from statistics import mean, median
import subprocess
import sys
import time
import zlib


NAME = "eff-371326717-lane"
DIR = Path(__file__).resolve().parent
ARCHIVED_FILES = ("mersenne_lane_t4.py", "mersenne_lane_t4.cu", "mersenne_lane_binary.cuh",
                  "mersenne_lane_carry.cuh", "mersenne_lane_field.cuh")
FILES = (*ARCHIVED_FILES, "mersenne_lane_rows.cuh")
DURATION = 330
REPORT_SHA256 = "b206c026da34f79acb753e971af0ed5874850dbff34dfae0bbef14804b116595"
RESOURCES = ("base", "correct5", "correct8", "odd5", "odd8",
             "first5", "second5", "first8", "second8")
LABELS = ("base", "packed", "wide", "packed_fft", "wide_fft", "correct5")
SIZES = {"input": 655360*8, "inverse": 655360*8, "next": 655360*8,
         "digits": 10485760*8, "outgoing": 5242880*8}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def sources(folder, names=FILES):
    return {name: digest(folder/name) for name in names}


def buffers():
    for name, size in SIZES.items():
        for layout in ("packed", "wide"):
            yield f"{layout}-{name}", name, size
        if name in ("digits", "outgoing"):
            yield "base_"+name, "base_"+name, size


def worker(cutoff):
    """Colab side. Send only small timing logs and hashes back to the controller."""
    report = {}

    def execute(label, command, limit):
        remaining = cutoff-time.time()-8
        require(remaining > 0, "worker deadline reached")
        start = time.perf_counter()
        task = subprocess.run(command, cwd=DIR, timeout=min(remaining, limit),
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        report[label+"_seconds"] = time.perf_counter()-start
        report[label] = task.stdout[-16000:]
        require(task.returncode == 0, f"{label} exited {task.returncode}")

    try:
        report["source"] = sources(DIR)
        compiler = next(c for c in ("g++-13", "g++-12", "g++-11", "g++") if shutil.which(c))
        report["command"] = ["nvcc", "-ccbin", compiler, "-std=c++17", "-O3", "-arch=sm_75",
                             "-Xptxas=-v", "mersenne_lane_t4.cu", "-ldl", "-o", "lane"]
        execute("version", ["nvcc", "--version"], 8)
        execute("build", report["command"], 65)
        execute("trial", ["./lane"], 80)
        report["hashes"] = {}
        for filename, _, size in buffers():
            path = DIR/filename
            require(path.stat().st_size == size, "wrong output size for "+filename)
            report["hashes"][filename] = digest(path)
    except Exception as error:
        report["error"] = repr(error)
    temp = DIR/"result.tmp"
    temp.write_text(json.dumps(report, allow_nan=False))
    temp.replace(DIR/"result.json")


def payload(folder):
    raw = json.dumps({name: (folder/name).read_text() for name in FILES}).encode()
    return base64.b64encode(zlib.compress(raw, 9)).decode()


def scripts(prefix, encoded, cutoff):
    heartbeat = prefix + f"""
import zlib
os.kill(int((folder/"armed").read_text()), 0)
(folder/"lease.tmp").write_text(str(min({cutoff!r}, time.time()+95)))
(folder/"lease.tmp").replace(folder/"lease")
"""
    setup = heartbeat + f"""
for name, body in json.loads(zlib.decompress(base64.b64decode({encoded!r}))).items():
    (folder/name).write_text(body)
with (folder/"driver.log").open("wb") as log:
    proc = subprocess.Popen([sys.executable, "-B", "mersenne_lane_t4.py", "--remote", "{cutoff}"],
                            cwd=folder, stdin=subprocess.DEVNULL, stdout=log, stderr=log,
                            start_new_session=True, close_fds=True)
print("RUNNING", proc.pid)
"""
    poll = heartbeat + """
result = folder/"result.json"
if result.exists():
    print("RESULT "+base64.b64encode(zlib.compress(result.read_bytes())).decode())
elif (folder/"driver.log").stat().st_size:
    raise RuntimeError("worker failed to start")
else:
    print("STAGE", "timing" if (folder/"lane").exists() else "building")
"""
    for script in (setup, poll):
        compile(script, "<Colab>", "exec")
    return setup, poll


def replay(client, active, encoded, reserve):
    cutoff = active["deadline"]-reserve
    setup, poll = scripts(client.prefix(active), encoded, cutoff)
    require(time.time()+30 < cutoff, "insufficient time to start workload")
    require("RUNNING" in client.remote(active, setup, 30), "worker could not start")
    last = None
    while time.time()+10 < cutoff:
        time.sleep(4)
        try:
            result = client.remote(active, poll, 20)
        except Exception:
            if time.time()+30 >= cutoff:
                raise
            result = client.remote(active, poll, 20)
        for line in result.splitlines():
            if line.startswith("RESULT "):
                return json.loads(zlib.decompress(base64.b64decode(line[7:], validate=True)))
            if line.startswith("STAGE ") and line != last:
                print(line, flush=True)
                last = line
    raise TimeoutError("component replay deadline reached")


def schedule(round_id):
    order = ("012345", "204531")[round_id//12]
    shift = min(round_id % 12, 11-round_id % 12)
    return [int(order[(offset+shift) % 6]) for offset in (0, 1, 5, 2, 4, 3)]


def timings(log):
    lines = iter(log.splitlines())
    require(next(lines) == "DEVICE Tesla T4 7 5 371326717 10485760", "unexpected device or input")
    for name in RESOURCES:
        line = next(lines)
        fields = line.split()
        require(fields[:2] == ["RESOURCE", name], "missing kernel "+name)
        regs, local, shared, threads = map(int, fields[2:])
        require(regs > 0 and min(local, shared) >= 0 and
                threads >= (512 if name.startswith(("first", "second")) else 128), "kernel limits")
        print(line)
    rounds = []
    clocks = [[] for _ in LABELS]
    memory = set()
    for i in range(24):
        row = {}
        for arm in schedule(i):
            fields = next(lines).split()
            require(fields[:4] == ["TIME", str(i), str(arm), "48"], "trial order differs")
            ms = float(fields[4])
            start, end, mem = map(int, fields[5:])
            require(math.isfinite(ms) and ms > 0 and min(start, end, mem) > 0, "invalid measurement")
            clocks[arm].extend((start, end))
            memory.add(mem)
            row[arm] = ms/48
        rounds.append(row)
    require(list(lines) == ["DONE"], "incomplete trial")
    print("Memory MHz", sorted(memory))
    for arm, name in enumerate(LABELS):
        sm = clocks[arm]
        print(f"{name} {mean(row[arm] for row in rounds):.6f} ms, "
              f"SM {mean(sm):.2f} MHz ({min(sm)}-{max(sm)})")
    return rounds, [mean(values) for values in clocks]


def compare(rows, clocks):
    from mersenne_lane_layout import DAY, VISIT, crossover_data, span_prices

    data = crossover_data()
    groups = (range(8), range(4), range(4, 8))
    costs = [span_prices(data, group, 371326717) for group in groups]
    _, margin, squares, products, _ = costs[0]
    allowance = 1000*margin/(squares+1.5*products)
    for arm in (1, 2, 5):
        diff = [row[arm]-row[0] for row in rows]
        halves = [mean(diff[:12]), mean(diff[12:])]
        leads = [mean(d for i, d in enumerate(diff) if (schedule(i).index(arm) <
                       schedule(i).index(0)) == first) for first in (True, False)]
        print(f"{LABELS[arm]} increment {mean(diff):.6f} median {median(diff):.6f} "
              f"range {min(diff):.6f}-{max(diff):.6f} ms, "
              f"halves {halves[0]:.6f}/{halves[1]:.6f}, leads {leads[0]:.6f}/{leads[1]:.6f}")
        if arm in (1, 2):
            print(f"residual allowance {allowance-mean(diff):.6f} ms, "
                  f"within allowance {sum(d < allowance for d in diff)}/24")
            for group, (base, margin, squares, products, _) in zip(groups, costs):
                sm = mean(hz for j in group for block in data[1][1][j*VISIT:(j+1)*VISIT]
                          for hz in block[2:10])
                count = squares+1.5*products
                print(f"prior visits {group.start+1}-{group.stop} SM {sm:.3f} MHz, "
                      f"budget {1000*margin/count:.6f} ms, serial {base/DAY:.5f} days")
                for label, scale in (("direct", 1), ("inverse-clock stress", clocks[arm]/sm)):
                    extra = mean(diff)*scale
                    saved = 1024*(margin-count*extra/1000)
                    print(f"{label} {extra:.6f} ms, {(base-saved)/DAY:.5f} days, "
                          f"saving {saved/base:.4%}, ratio {base/(base-saved):.6f}")
    print("packed carry inferred from full minus transform minus base (ms)",
          round(mean(row[1]-row[3]-row[0] for row in rows), 6))


def inspect_run(run, reference, *, archived):
    budget = json.loads((run/"budget.json").read_bytes())
    require(budget["active"] is None and len(budget["history"]) == 1, "unresolved assignment")
    receipt, = budget["history"]
    meter = receipt["release_meter"]
    require(meter["rate"] == meter["count"] == 0 and not meter["endpoints"], "meter not idle")
    report_file = run/"report.json"
    if archived:
        require(digest(report_file) == REPORT_SHA256, "report digest changed")
    print("Report", digest(report_file))
    report = json.loads(report_file.read_bytes())
    if "error" in report:
        print(report.get("build", "")[-1800:], report.get("trial", "")[-800:])
        raise RuntimeError(report["error"])
    names = ARCHIVED_FILES if archived else FILES
    require(sources(run/"source", names) == receipt["source"] == report["source"], "source mismatch")
    expected = {filename: reference[name] for filename, name, _ in buffers()}
    require(report["hashes"] == expected, "device buffers disagree with CPU reference")
    print("PASS all 12 buffers, build and trial seconds",
          round(report["build_seconds"], 3), round(report["trial_seconds"], 3))
    compare(*timings(report["trial"]))
    print("CU estimated and metered", round(budget["elapsed_estimate"], 6), round(budget["metered"], 6))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--run", action="store_true", help="allocate one supervised Colab T4")
    mode.add_argument("--verify", action="store_true", help="recheck saved results offline")
    mode.add_argument("--remote", type=float, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.remote is not None:
        return worker(args.remote)

    import fcntl
    from mersenne_lane_expected import expected
    from mersenne_native_t4 import RACE, RATE, supervised_t4, transport

    run = RACE/"cuda-371326717-lane"
    budget = run/"budget.json"
    if args.verify:
        return inspect_run(run, expected(), archived=True)
    encoded = payload(DIR)
    scripts("", encoded, time.time()+DURATION)
    print("Payload bytes", len(encoded), flush=True)
    if not args.run:
        print("CPU reference", expected())
        return
    transport.RATE_CEILING = RATE
    run.mkdir(mode=0o700, exist_ok=True)
    with (run/"run.lock").open("a+") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        client = transport.Colab(NAME, "T4")
        if budget.exists():
            previous = json.loads(budget.read_bytes())
            if previous["active"]:
                transport.release(client, previous, budget)
            raise SystemExit("One-time T4 allocation already ended")
        reference = expected()
        folder = run/"source"
        folder.mkdir(exist_ok=True)
        for name in FILES:
            shutil.copyfile(DIR/name, folder/name)
        require(encoded == payload(folder), "source changed during packaging")
        supervised_t4(client, run, DURATION, dict(source=sources(folder)),
                      lambda active: replay(client, active, encoded, transport.RELEASE_RESERVE))
    inspect_run(run, reference, archived=False)


if __name__ == "__main__":
    for sig in (signal.SIGTERM, signal.SIGHUP):
        signal.signal(sig, lambda *_: sys.exit(128))
    main()
