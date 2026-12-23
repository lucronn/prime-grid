"""Package a generalized Fermat product check, supervise one T4 or verify its receipt."""

import argparse
import base64
import bz2
import fcntl
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import time
import uuid


DIR = Path(__file__).resolve().parent
DRIVER = Path(__file__).name
ODD = 90_999_989
LOCAL = (DRIVER, "gfn_product.cu", "gfn_oracle.cpp", "gfn_bridge.cuh")
QUARTET = ("quartet_radix.h", "quartet_carry.cuh", "quartet_lazy.cuh",
           "quartet_lazy_carry.cuh", "quartet_bench.cu", "quartet_lazy_validate.cpp",
           "quartet_validate.cpp")
SCHEDULE = "quartet_schedule.h"
COMPILERS = ("g++-13", "g++-12", "g++-11", "g++")


def require(ok, reason):
    if not ok:
        raise RuntimeError(reason)


def sources(folder, names=(*LOCAL, *QUARTET, SCHEDULE)):
    return {name: hashlib.sha256((folder/name).read_bytes()).hexdigest() for name in names}


def build(compiler, local_gmp):
    require(compiler in COMPILERS, "unexpected host compiler")
    includes = []
    libraries = ["-lgmpxx", "-lgmp"]
    if local_gmp:
        includes = ["-Iusr/include", "-Iusr/include/x86_64-linux-gnu"]
        libraries = ["usr/lib/x86_64-linux-gnu/libgmpxx.a", "usr/lib/x86_64-linux-gnu/libgmp.a"]
    return ["nvcc", "-ccbin", compiler, "-std=c++17", "-O3", "-arch=sm_75",
            "-Xcompiler=-pthread", f"-DQUARTET_ODD={ODD}", *includes, "-o", "check",
            "gfn_product.cu", "gfn_oracle.cpp", *libraries]


class Trial:
    """Product settings and the interface used by the lease and polling supervisors."""
    outer = True
    mode = "gfn"
    flags = {}
    window = 135
    pointer = "latest.json"
    name = "gfn-product"
    driver = DRIVER
    files = (*LOCAL, *QUARTET, SCHEDULE)
    identity = {"odd": ODD}
    success = "PASS GFN"
    needs_gmp = True
    build = staticmethod(build)

    @classmethod
    def from_record(cls, record):
        require(all(record.get(k) == v for k, v in cls.identity.items()), "wrong "+cls.name+" record")
        return cls()

    @staticmethod
    def payload():
        import gfn_prepare

        require(gfn_prepare.D == ODD, "inconsistent proof prefix")
        data = {name: (DIR/name).read_text() for name in LOCAL}
        quartet = DIR.parent/"eff-prime-search"
        data.update({name: (quartet/name).read_text() for name in QUARTET})
        data[SCHEDULE] = gfn_prepare.schedule()
        return data


def passed(output, expected=Trial.success):
    lines = output.splitlines()
    return bool(lines) and lines[-1] == expected


def worker(cutoff, attempt, trial=Trial):
    """Run in a fresh assignment directory under the independent watchdog."""
    report = dict(attempt=attempt, **trial.identity)

    def execute(label, command):
        (DIR/"stage").write_text(label)
        remaining = cutoff-time.time()
        require(remaining > 0, "worker deadline")
        start = time.monotonic()
        task = subprocess.run(command, cwd=DIR, timeout=remaining, capture_output=True, text=True)
        report[label+"_seconds"] = time.monotonic()-start
        report[label] = task.stdout
        report[label+"_stderr"] = task.stderr[-16000:]
        report[label+"_exit"] = task.returncode
        require(task.returncode == 0, f"{label} exited {task.returncode}")

    try:
        os.kill(int((DIR.parent/"armed").read_text()), 0)
        require(not (DIR/"check").exists(), "stale executable")
        report["source"] = sources(DIR, trial.files)
        execute("version", ["nvcc", "--version"])
        compiler = next(c for c in COMPILERS if shutil.which(c))
        local_gmp = trial.needs_gmp and not Path("/usr/include/gmpxx.h").is_file()
        if local_gmp:
            # Stock Colab can lack development headers. Extract into this trial only.
            execute("download", ["apt-get", "download", "libgmp-dev", "libgmpxx4ldbl"])
            for index, package in enumerate(sorted(DIR.glob("*.deb"))):
                execute(f"extract{index}", ["dpkg-deb", "-x", package.name, "."])
        command = trial.build(compiler, local_gmp)
        report.update(compiler=compiler, local_gmp=local_gmp, command=command)
        execute("build", command)
        execute("trial", ["./check"])
        require(passed(report["trial"], trial.success), "missing final "+trial.success)
    except Exception as error:
        report["error"] = repr(error)
    temp = DIR/"result.tmp"
    temp.write_text(json.dumps(report, allow_nan=False))
    temp.replace(DIR/"result.json")


def supervisor(trial=Trial):
    # Bind our worker to a private instance so quartic trials keep their own configuration.
    path = DIR/"prime_norm_window_wheel_quartict4.py"
    spec = importlib.util.spec_from_file_location("gfn_supervisor", path)
    runner = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(runner)
    runner.Trial = trial
    runner.DRIVER = trial.driver
    return runner


def package(runner):
    trial = runner.Trial
    data = trial.payload()
    require(set(data) == set(trial.files) and all(data.values()), "missing or empty source")
    encoded = base64.b64encode(bz2.compress(json.dumps(data).encode())).decode()
    runner.scripts("", encoded, time.time()+trial.window, "test")
    print(trial.name, trial.identity, "payload bytes", len(encoded), flush=True)
    return data, encoded


def inspect_run(run, runner):
    from mersenne_native_t4 import RATE, transport

    ledger = json.loads((run/"budget.json").read_bytes())
    require(ledger["active"] is None and len(ledger["history"]) == 1, "unresolved assignment")
    receipt, = ledger["history"]
    trial = runner.Trial.from_record(receipt)
    initial = receipt["initial_meter"]
    final = receipt["release_meter"]
    require(transport.idle(initial) and transport.idle(final), "meter not idle")
    require(receipt["gpu"] == "T4" and receipt["attempt"] == run.name and
            receipt["ceiling"] == RATE, "wrong assignment")
    if receipt["zero_balance"]:
        checks = receipt["meter_checks"]
        require(initial["balance"] == final["balance"] == 0 and len(checks) >= 3 and
                all(runner.within_allowance(m, receipt["endpoint"], RATE) for m in checks) and
                max(m["rate"] for m in checks) == receipt["peak_rate"], "outside free allowance")
    else:
        require(initial["balance"] > 1 and 0 < receipt["peak_rate"] <= RATE, "invalid paid rate")
    path = run/"report.json"
    require(path.is_file(), "assignment ended without a report")
    require(receipt["started"] <= receipt["received"] <= receipt["started"]+trial.window and
            receipt["received"] <= receipt["released"], "invalid receipt time")
    report = json.loads(path.read_bytes())
    runner.Trial.from_record(report)
    require(report["attempt"] == run.name and
            runner.digest(path) == receipt["report_sha256"], "wrong or altered report")
    print(report.get("trial", ""), flush=True)
    if "error" in report:
        for key, value in report.items():
            if key.endswith("_stderr") and value:
                print(value[-3000:], file=sys.stderr)
        raise RuntimeError(report["error"])
    require(sources(run/"source", trial.files) == report["source"] == receipt["source"], "source mismatch")
    require(report["command"] == trial.build(report["compiler"], report["local_gmp"]),
            "unexpected compiler command")
    require(all(report[key+"_exit"] == 0 for key in ("version", "build", "trial"))
            and passed(report["trial"], trial.success), "incomplete "+trial.name+" check")
    print("Build and trial seconds", round(report["build_seconds"], 3),
          round(report["trial_seconds"], 3))
    print("Report", receipt["report_sha256"], "estimated and metered CU",
          round(ledger["elapsed_estimate"], 6), round(ledger["metered"], 6))
    return report


def run_once(base, runner, client):
    from mersenne_native_t4 import HARDWARE, RATE, supervised_t4, transport

    trial = runner.Trial
    base.mkdir(mode=0o700, parents=True, exist_ok=True)
    with (base/"run.lock").open("a+") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        transport.RATE_CEILING = RATE
        pointer = base/trial.pointer
        if pointer.exists():
            prior = runner.latest(base)/"budget.json"
            if prior.exists():
                ledger = json.loads(prior.read_bytes())
                if ledger["active"]:
                    transport.release(client, ledger, prior)
                    raise SystemExit("Recovered prior assignment. Run again for a new trial.")

        attempt = uuid.uuid4().hex
        run = base/attempt
        run.mkdir(mode=0o700)
        transport.save(pointer, dict(attempt=attempt))
        print("Archive", run, flush=True)
        data, encoded = package(runner)
        folder = run/"source"
        folder.mkdir()
        for name, body in data.items():
            (folder/name).write_text(body)
        initial = client.meter()
        require(transport.idle(initial), "Colab account busy")
        details = dict(attempt=attempt, **trial.identity, source=sources(folder, trial.files),
                       zero_balance=initial["balance"] == 0, ceiling=RATE)
        if details["zero_balance"]:
            runner.supervised_zero_balance(client, run, initial, details, encoded, transport,
                                           HARDWARE["T4"])
        else:
            reserve = transport.RELEASE_RESERVE
            supervised_t4(client, run, trial.window+reserve, details,
                          lambda active: runner.replay(client, active, encoded, reserve))
        return inspect_run(run, runner)


def main(trial=Trial, description=__doc__):
    for sig in (signal.SIGTERM, signal.SIGHUP):
        signal.signal(sig, lambda *_: sys.exit(128))
    parser = argparse.ArgumentParser(description=description)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--run", action="store_true", help="request one supervised T4 validation")
    mode.add_argument("--verify", nargs="?", const="", metavar="ATTEMPT", help="offline, latest by default")
    mode.add_argument("--status", action="store_true", help="read Colab availability only")
    mode.add_argument("--remote", nargs=2, help=argparse.SUPPRESS)
    parser.add_argument("--gfn", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.remote:
        require(args.gfn, "missing GFN worker mode")
        return worker(float(args.remote[0]), args.remote[1], trial)
    require(__debug__, "run with assertions enabled")
    from mersenne_guarded_replay import RACE
    base = RACE/("cuda-"+trial.name)
    runner = supervisor(trial)
    if args.verify is not None:
        return inspect_run(runner.latest(base, args.verify), runner)
    if not args.run and not args.status:
        return package(runner)
    from mersenne_native_t4 import transport
    client = transport.Colab("eff-"+trial.name, "T4")
    if args.status:
        meter = client.meter()
        print("Balance", meter["balance"], "CU/hour", meter["rate"], "assignments", meter["count"],
              "idle", transport.idle(meter))
        return
    return run_once(base, runner, client)


if __name__ == "__main__":
    main()
