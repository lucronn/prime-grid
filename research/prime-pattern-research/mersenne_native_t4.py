"""Package, run once, or recheck a supervised T4 comparison of 10M and 11M PRPLL."""

import argparse
import base64
import fcntl
import json
import os
from pathlib import Path
import re
import signal
from statistics import mean
import sys
import tempfile
import time
import uuid
import zlib

from mersenne_guarded_replay import RACE, digest
from mersenne_native_build import REVISION
from mersenne_native_checked import CANDIDATE, INTERVAL, PLANS, results, validate_controls
from mersenne_native_package import package
from mersenne_native_reference import EXPECTED

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "eff-prime-search"))
import colab_tf_band as transport
from colab_prp import HARDWARE, require


RUN = RACE / "cuda-408944629-two-fields"
LAYOUT_RUN = RACE / "cuda-408944629-layout"
INTERLEAVE_RUN = RACE / "cuda-408944629-interleave"
GEOMETRIC_RUN = RACE / "cuda-408944629-geometric"
DIRECT_RUN = RACE / "cuda-389151821-direct"
CROSSOVER_RUN = RACE / "cuda-389151821-crossover"
WINOGRAD_RUN = RACE / "cuda-389151821-winograd"
ELEVEN_RUN = RACE / "cuda-389151821-eleven"
LANE_RUN = RACE / "cuda-371326717-integrated"
DIRECT_MODES = {DIRECT_RUN: "direct", CROSSOVER_RUN: "crossover",
                WINOGRAD_RUN: "winograd", ELEVEN_RUN: "eleven", LANE_RUN: "lane"}
BUDGET = RUN / "budget.json"
REPORT = RUN / "report.json"
WORKER = Path(__file__).with_name("mersenne_native_t4_worker.py")
NAME = "eff-408944629-two-fields"
RATE = 1.32
DURATION = 540
VISITS = [(10, "alias"), (11, "recover"), (11, "record"),
          (10, "compare"), (10, "compare"), (11, "compare")]


def stage_summary(trials):
    # Readback is paid once per check. Arithmetic grows with the interval length.
    times = {10: [], 11: []}
    for trial in trials:
        for line in trial["log"].splitlines():
            if line.startswith("INTERVAL "):
                times[trial["size"]].append([float(v) for v in line.split()[2:6]])
    for name, values in times.items():
        stages = [mean(samples) for samples in zip(*values)]
        core = [sum(row[:3])/INTERVAL for row in values]
        print(f"{name}M stage means per {INTERVAL} steps (ms):",
              *(f"{x:.5f}" for x in stages))
        print(f"{name}M arithmetic/step {mean(core):.5f} ms "
              f"(range {min(core):.5f} to {max(core):.5f}), read/check {stages[3]/INTERVAL:.5f} ms")
    new, old = (mean(sum(row[:3]) for row in times[size]) for size in (10, 11))
    print(f"Arithmetic including products and verification: saving {1-new/old:.3%}")


def verify(report, receipt, *, layout=False, interleave=False, geometric=False, direct=False,
           crossover=False, winograd=False, eleven=False):
    require(report["source"] == receipt["archive"] and report["worker"] == receipt["worker"],
            "source or worker differs from preallocation receipt")
    require(report["device"].startswith("Tesla T4, 7.5,"), "incorrect device")
    if receipt.get("lane"):
        from mersenne_lane_integrated import verify_lane
        return verify_lane(report)
    if eleven:
        from mersenne_eleven_t4 import verify_eleven
        return verify_eleven(report)
    if winograd:
        from mersenne_winograd_t4 import verify_winograd
        return verify_winograd(report)
    if crossover:
        from mersenne_crossover_t4 import verify_crossover
        return verify_crossover(report)
    if direct:
        from mersenne_direct_t4 import verify_direct
        return verify_direct(report)
    require(report["hashes"] == EXPECTED, "registers differ from independent GMP replay")
    if geometric:
        from mersenne_geometric_t4 import verify_geometric
        return verify_geometric(report)
    if interleave:
        from mersenne_native_interleave import verify_interleave
        return verify_interleave(report)
    if layout:
        from mersenne_native_layout import verify_layout
        return verify_layout(report)
    require([(t["size"], t["mode"]) for t in report["trials"]] == VISITS, "incomplete replay")
    samples = {10: [], 11: []}
    for trial in report["trials"]:
        size, mode, log = trial["size"], trial["mode"], trial["log"]
        options = re.findall(r"^CUDA_OPTIONS graphs=(\d) inplace=(\d) long_carry=0 cache=1$", log, re.M)
        require(len(options) == 1 and (size == 11 or options == [("0", "0")]),
                "unexpected CUDA configuration")
        require(f"FFT: {size}M {PLANS[f'{size}x1024']} " in log, "wrong transform")
        if mode in ("alias", "recover"):
            validate_controls(log, size)
            if size == 10:
                alarms = re.findall(r"^CHECKSUM .* near=(\d+) wide=(\d+) discrepancy=", log, re.M)
                require([int(wide) for _, wide in alarms] ==
                        [536870383]*3 + [2516069073, 3557457959, 2295840348, 1605618879],
                        "unexpected second-field discrepancy")
                require([int(near) > 0 for near, _ in alarms] == [False]*3 + [True]*2 + [False]*2,
                        "unexpected range signal")
        else:
            samples[size].append(results(log, size, mode == "compare", guard=size == 10))
    print("PASS all four independent GMP endpoints and both visit orders")
    for group, name in enumerate(("first", "reverse")):
        new, old = (mean(samples[size][group]) for size in (10, 11))
        print(f"{name} pair: guarded {new:.5f}, stock {old:.5f} ms/step, saving {1-new/old:.3%}")
    new, old = (mean(t for pair in samples[size] for t in pair) for size in (10, 11))
    print(f"Combined: guarded {new:.5f}, stock {old:.5f} ms/step, saving {1-new/old:.3%}")
    stage_summary(report["trials"])


def replay(client, active, archive):
    from colab_cli.contents import ContentsClient
    session = client.state.get_session(client.name)
    require(session.endpoint == active["endpoint"], "Colab assignment changed")
    cutoff = active["deadline"] - transport.RELEASE_RESERVE
    folder = "content/eff-mfaktc-band-" + active["notebook"]
    ContentsClient(session).upload(str(archive), folder + "/source.tar.gz")
    prefix = client.prefix(active) + f"""
os.kill(int((folder / "armed").read_text()), 0)
(folder / "lease.tmp").write_text(str(min({cutoff!r}, time.time()+95)))
(folder / "lease.tmp").replace(folder / "lease")
"""
    layout = active.get("layout", False)
    mode = next((key for key in ("eleven", "crossover", "direct", "geometric", "interleave")
                 if active.get(key)), None)
    if mode:
        requests = [dict(name="Resident", size=10 if active.get("winograd") else 11,
                         guard=False, mode=mode)]
    elif layout:
        from mersenne_native_layout import visits
        requests = visits()
    else:
        requests = [dict(name=f"{s}M", size=s, guard=s == 10, mode=mode) for s, mode in VISITS]
    config = dict(archive=active["archive"], revision=REVISION, cutoff=cutoff, visits=requests,
                  layout=layout, plans={str(s): PLANS[f"{s}x1024"] for s in (10, 11)})
    if active.get("lane"):
        from mersenne_lane_integrated import EXPONENT, REGISTERS
        config.update(width=(EXPONENT + 7)//8, registers=REGISTERS)
    elif mode == "crossover":
        from mersenne_crossover_t4 import EXPONENT, REGISTERS
        config.update(width=(EXPONENT + 7)//8, registers=REGISTERS)
    elif mode in ("direct", "eleven"):
        from mersenne_direct_t4 import EXPONENT, REGISTERS
        config.update(width=(EXPONENT + 7)//8, registers=REGISTERS)
    else:
        config.update(width=(CANDIDATE + 7)//8, expected=EXPECTED)
    require(digest(WORKER) == active["worker"], "worker changed after packaging")
    setup = prefix + f"""
runner = folder / "run.py"
runner.write_bytes(base64.b64decode({base64.b64encode(WORKER.read_bytes()).decode()!r}))
(folder / "config.json").write_text(json.dumps({config!r}))
with (folder / "driver.log").open("wb") as log:
    proc = subprocess.Popen([sys.executable, str(runner)], cwd=folder, stdin=subprocess.DEVNULL,
                            stdout=log, stderr=log, start_new_session=True, close_fds=True)
print("RUNNING", proc.pid)
"""
    require("RUNNING" in client.remote(active, setup, 32), "worker failed to start")
    status = prefix + """
import zlib
report = folder / "report.json"
if report.exists():
    print("DONE " + base64.b64encode(zlib.compress(report.read_bytes())).decode())
elif (folder / "progress").exists():
    label = (folder / "progress").read_text()
    if label.startswith("Building "):
        label += " objects " + str(len(list(folder.glob("*/build-cuda/*.o"))))
    elif label.startswith("Resident "):
        log = (folder / "latest.log").read_bytes()[-64000:]
        label += f" warming {log.count(b'WARM ')} plans, {log.count(b'BLOCK ')} blocks, {log.count(b'END ')} checks"
        if b"BEGIN_GCD" in log:
            label += " checking units"
        if b"DIRECT " in log or b"CROSSOVER " in log:
            label += f", {log.count(b'ROW ')} comparisons"
    print("PROGRESS " + label)
elif (folder / "driver.log").stat().st_size:
    raise RuntimeError("worker could not initialize")
"""
    last = None
    while time.time() + 10 < cutoff:
        time.sleep(7)
        try:
            data = client.remote(active, status, 20)
        except Exception:
            if time.time() + 30 >= cutoff:
                raise
            data = client.remote(active, status, 20)
        for line in data.splitlines():
            if line.startswith("DONE "):
                return json.loads(zlib.decompress(base64.b64decode(line[5:], validate=True)))
            if line.startswith("PROGRESS ") and line != last:
                print(line, flush=True)
                last = line
    raise TimeoutError("Colab replay reached its cutoff")


def allocate(client, archive, run):
    layout = run == LAYOUT_RUN
    duration = {LAYOUT_RUN: 720, INTERLEAVE_RUN: 720, GEOMETRIC_RUN: 900,
                DIRECT_RUN: 800, CROSSOVER_RUN: 1360, WINOGRAD_RUN: 675,
                ELEVEN_RUN: 950, LANE_RUN: 690}.get(run, DURATION)
    details = dict(layout=layout, interleave=run == INTERLEAVE_RUN, geometric=run == GEOMETRIC_RUN,
                   direct=run in (DIRECT_RUN, WINOGRAD_RUN, LANE_RUN), crossover=run == CROSSOVER_RUN,
                   lane=run == LANE_RUN,
                   winograd=run == WINOGRAD_RUN, eleven=run == ELEVEN_RUN,
                   archive=digest(archive), worker=digest(WORKER))
    supervised_t4(client, run, duration, details, lambda active: replay(client, active, archive))


def supervised_t4(client, run, duration, details, experiment):
    """Run one timed workload inside the existing assignment and shutdown safeguards."""
    budget = run / "budget.json"
    meter = client.meter()
    require(transport.idle(meter) and meter["balance"] > 1, "Colab busy or balance too low")
    start = time.time()
    active = dict(notebook=str(uuid.uuid4()), started=start, deadline=start+duration,
                  initial_meter=meter, gpu="T4", **details)
    ledger = dict(active=active, initial_balance=meter["balance"], elapsed_estimate=0, metered=0, history=[])
    transport.save(budget, ledger)
    try:
        os.environ["COLAB_CLI_REQUEST_TIMEOUT"] = "125"
        try:
            active["endpoint"] = client.create(active)
        finally:
            os.environ["COLAB_CLI_REQUEST_TIMEOUT"] = "9"
        transport.save(budget, ledger)
        current = client.meter()
        active["peak_rate"] = current["rate"]
        transport.save(budget, ledger)
        require(current["endpoints"] == [active["endpoint"]] and current["count"] == 1
                and 0 < current["rate"] <= RATE, "unexpected assignment or price")
        client.arm(active, *HARDWARE["T4"])
        print("T4 assigned and watchdog armed at", current["rate"], "CU/hour", flush=True)
        report = experiment(active)
        transport.save(run / "report.json", report)
    finally:
        transport.release(client, ledger, budget)
        meter = ledger["history"][-1]["release_meter"]
        print("Released, assignments", meter["count"], "CU/hr", meter["rate"],
              "balance", meter["balance"], "elapsed estimate", round(ledger["elapsed_estimate"], 5),
              "CU", flush=True)


def inspect_run(run=RUN):
    ledger = json.loads((run / "budget.json").read_bytes())
    require(ledger["active"] is None and len(ledger["history"]) == 1, "assignment unresolved")
    if run in DIRECT_MODES:
        receipt = ledger["history"][0]
        mode = DIRECT_MODES[run]
        require(receipt[mode] and receipt["archive"] == digest(run / "source.tar.gz")
                and receipt["worker"] == digest(run / WORKER.name), "direct archive mismatch")
    if run == DIRECT_RUN:
        from mersenne_direct_t4 import REPORT_SHA256
        require(digest(run / "report.json") == REPORT_SHA256, "direct report changed")
    elif run == CROSSOVER_RUN:
        from mersenne_crossover_t4 import REPORT_SHA256
        require(digest(run / "report.json") == REPORT_SHA256, "crossover report changed")
    elif run == WINOGRAD_RUN:
        from mersenne_winograd_t4 import REPORT_SHA256
        require(digest(run / "report.json") == REPORT_SHA256, "winograd report changed")
    elif run == ELEVEN_RUN:
        from mersenne_eleven_t4 import REPORT_SHA256
        require(digest(run / "report.json") == REPORT_SHA256, "eleven report changed")
    elif run == LANE_RUN:
        from mersenne_lane_integrated import REPORT_SHA256
        require(digest(run / "report.json") == REPORT_SHA256, "integrated report changed")
    report = json.loads((run / "report.json").read_bytes())
    if "error" in report:
        print(report.get("diagnostic", ""))
        raise RuntimeError(report["error"])
    return verify(report, ledger["history"][0], layout=run == LAYOUT_RUN,
                  interleave=run == INTERLEAVE_RUN, geometric=run == GEOMETRIC_RUN,
                  direct=run == DIRECT_RUN, crossover=run == CROSSOVER_RUN, winograd=run == WINOGRAD_RUN,
                  eleven=run == ELEVEN_RUN)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--run", action="store_true", help="allocate a single supervised T4")
    mode.add_argument("--verify", action="store_true", help="recheck the saved evidence offline")
    experiment = parser.add_mutually_exclusive_group()
    experiment.add_argument("--layout", action="store_const", dest="experiment", const=LAYOUT_RUN,
                            help="compare four configurations up to 2,048 steps")
    experiment.add_argument("--interleave", action="store_const", dest="experiment", const=INTERLEAVE_RUN,
                            help="alternate resident plans every 64 steps")
    experiment.add_argument("--geometric", action="store_const", dest="experiment", const=GEOMETRIC_RUN,
                            help="check three independent geometric products at full width")
    experiment.add_argument("--direct", action="store_const", dest="experiment", const=DIRECT_RUN,
                            help="compare direct and ordinary checks on exponent 389151821")
    experiment.add_argument("--crossover", action="store_const", dest="experiment", const=CROSSOVER_RUN,
                            help="measure both verification schedules over 49,280 advances")
    experiment.add_argument("--winograd", action="store_const", dest="experiment", const=WINOGRAD_RUN,
                            help="compare stock and four-product 10M kernels on the same trajectory")
    experiment.add_argument("--eleven", action="store_const", dest="experiment", const=ELEVEN_RUN,
                            help="compare 11M arithmetic, row order and direct stores")
    experiment.add_argument("--lane", action="store_const", dest="experiment", const=LANE_RUN,
                            help="compare 11M with corrected 10M at exponent 371326717")
    args = parser.parse_args()
    run = args.experiment or RUN
    budget = run / "budget.json"
    if args.verify:
        return inspect_run(run)
    if not __debug__:
        raise RuntimeError("source digest checks require assertions")
    with tempfile.TemporaryDirectory() as temp:
        archive = Path(temp) / "source.tar.gz"
        package(archive, layout=run == LAYOUT_RUN, interleave=run == INTERLEAVE_RUN,
                geometric=run == GEOMETRIC_RUN, direct=run == DIRECT_RUN, crossover=run == CROSSOVER_RUN,
                winograd=run == WINOGRAD_RUN, eleven=run == ELEVEN_RUN, lane=run == LANE_RUN)
        compile(WORKER.read_bytes(), str(WORKER), "exec")
        print("Packaged bytes", archive.stat().st_size, flush=True)
        if not args.run:
            return
        transport.RATE_CEILING = RATE
        run.mkdir(mode=0o700, exist_ok=True)
        with (run / "run.lock").open("a+") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            if run == LANE_RUN:
                name = "eff-371326717-integrated"
            elif run in DIRECT_MODES:
                name = "eff-389151821-" + DIRECT_MODES[run]
            else:
                name = {RUN: NAME, LAYOUT_RUN: NAME + "-layout", INTERLEAVE_RUN: NAME + "-interleave",
                        GEOMETRIC_RUN: NAME + "-geometric"}[run]
            client = transport.Colab(name, "T4")
            if budget.exists():
                previous = json.loads(budget.read_bytes())
                if previous["active"]:
                    transport.release(client, previous, budget)
                raise SystemExit("One-time T4 allocation already ended")
            if run in DIRECT_MODES or run in (INTERLEAVE_RUN, GEOMETRIC_RUN):
                for path in (archive, WORKER):
                    (run / path.name).write_bytes(path.read_bytes())
            allocate(client, archive, run)
        inspect_run(run)


if __name__ == "__main__":
    for sig in (signal.SIGTERM, signal.SIGHUP):
        signal.signal(sig, lambda *_: sys.exit(128))
    main()
