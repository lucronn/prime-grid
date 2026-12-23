"""Supervise one short quartic CUDA trial or recheck a saved T4 report offline."""

import argparse
import base64
import bz2
import hashlib
from importlib import import_module
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import time
import uuid
import zlib


DIR = Path(__file__).resolve().parent
NAME = "eff-quartic-96"
PREFIX = "prime_norm_window_wheel_quartic"
DRIVER = PREFIX+"t4.py"
VALIDATOR = PREFIX+"device.py"
PARAMS = PREFIX+"deviceparams.hpp"
PARITIES = ("odd", "even")
SIZE = 6_291_456*8+4
TURN_VARIANTS = {
    "shuffle": "warp shuffles",
    "sixteen": "sixteen-lane rows",
    "triple": "three-product bridge and diagonal",
    "bridge": "three-product bridge only",
    "single": "one-comparison field sums against the three-product bridge",
    "fold": "folded butterfly signs against one-comparison sums",
}
CARRY_VARIANTS = {"emit": "combined carry", "turn": "quarter turns", **TURN_VARIANTS}


class Trial:
    FLAG_NAMES = ("outer", "confirm", "stress", "pair", "inner", "limb", "chain", *CARRY_VARIANTS)

    def __init__(self, outer=False, confirm=False, stress=False, pair=False, inner=False, limb=False,
                 chain=False, emit=False, turn=False, shuffle=False, sixteen=False, triple=False,
                 bridge=False, single=False, fold=False):
        if chain:
            limb = confirm = True
        self.shuffle = shuffle
        self.sixteen = sixteen
        self.triple = triple
        self.bridge = bridge
        self.single = single
        self.fold = fold
        kernels = [name for name in TURN_VARIANTS if getattr(self, name)]
        if len(kernels) > 1:
            raise ValueError("choose one kernel comparison")
        if kernels:
            turn = True
        if turn:
            emit = True
        if emit:
            if confirm and not chain:
                raise ValueError("combined carry uses the short first or longer second fixture")
            limb = True
        if sum((confirm or inner or limb, stress, pair)) > 1 or (inner and limb):
            raise ValueError("incompatible trial modes")
        self.outer = outer or confirm or stress or pair or inner or limb
        self.confirm = confirm
        self.stress = stress
        self.pair = pair
        self.inner = inner
        self.limb = limb
        self.chain = chain
        self.emit = emit
        self.turn = turn
        self.files = (DRIVER, PREFIX+"device.cu", PREFIX+"devicecarry.cuh", PREFIX+"devicefft.cuh")
        self.build = ["nvcc", "-std=c++17", "-O3", "-arch=sm_75", "-Xptxas=-v"]
        if self.outer:
            self.files += (PREFIX+"outer.cuh", PREFIX+"trace.cuh")
            self.build.append("-DQUARTIC_OUTER")
            if confirm:
                self.build.append("-DQUARTIC_CONFIRM")
            if stress:
                self.build.append("-DQUARTIC_STRESS")
            self.steps = (1, 2, 16 if confirm or inner or limb else 8)
            self.arms = ("negative", "positive", "layout" if stress else "outer", "trace", "joint")
            self.window = 150
            self.mode = "stress" if stress else "outer"
            if confirm:
                self.mode = "confirm"
            if pair:
                self.mode = "pair"
                self.arms = ("oddtrace", "eventrace", "oddfull", "evenfull")
            if inner or limb:
                self.mode = "limb" if limb else "inner"
                if chain:
                    self.steps = (1, 2, 96)
                    self.build.append("-DQUARTIC_CHAIN")
                    self.mode += "-chain"
                elif confirm:
                    self.mode += "-confirm"
                self.arms = ("control", "aligned", "limb") if limb else ("control", "six", "split", "two")
                if emit:
                    self.arms = ("emit", "turn") if turn else ("limb", "emit")
                    if kernels:
                        control = {"single": "bridge", "fold": "single"}.get(kernels[0], "turn")
                        self.arms = (control, kernels[0])
                    self.mode = self.arms[1] + ("-chain" if chain else "")
                self.files += (PREFIX+"inner.cuh", PREFIX+"cubic.cuh")
                self.build.append("-DQUARTIC_INNER")
            self.pointer = f"latest-{self.mode}.json"
        else:
            self.steps = (1, 2, 4)
            self.arms = ("negative", "positive", "fused")
            self.window = 100
            self.pointer = "latest.json"
        if pair or inner or limb:
            self.validator = PREFIX+("emit" if emit else self.mode.split("-")[0])+".py"
            self.dependencies = (VALIDATOR, PREFIX+"deviceref.cpp", PREFIX+"gmp.hpp",
                                 PREFIX+"carry.hpp", PREFIX+"panel.hpp")
            if limb:
                self.dependencies += (PREFIX+"inner.py",)
            if emit:
                self.dependencies += (PREFIX+"limb.py",)
        else:
            self.validator = VALIDATOR
            self.dependencies = ()
        if pair:
            self.files += (PREFIX+"pair.cuh", PREFIX+"pairmain.cu")
            generated = tuple(PREFIX+side+ext for side in PARITIES for ext in ("params.hpp", ".cu"))
            self.build += [PREFIX+"odd.cu", PREFIX+"even.cu", PREFIX+"pairmain.cu"]
        elif emit:
            self.files += (PREFIX+"limb.cuh", PREFIX+"emit.cu")
            generated = (PARAMS,)
            if turn:
                self.build.append("-DQUARTIC_TURN")
            if kernels:
                kernel, = kernels
                if kernel in ("shuffle", "sixteen"):
                    self.files += (PREFIX+kernel+".cuh",)
                if fold:
                    self.build.append("-DQUARTIC_SINGLE")
                self.build.append("-DQUARTIC_"+kernel.upper())
            self.build.append(PREFIX+"emit.cu")
        elif limb:
            self.files += (PREFIX+"limb.cuh", PREFIX+"limbtrial.cuh", PREFIX+"limbmain.cu")
            units = tuple(PREFIX+arm+".cu" for arm in self.arms)
            generated = (PARAMS, *units)
            self.build += [*units, PREFIX+"limbmain.cu"]
        else:
            generated = (PARAMS,)
            self.build.append(PREFIX+"device.cu")
        self.build += ["-ldl", "-o", "quartic"]
        self.sources = self.files + generated
        self.outputs = tuple(f"{arm}{step}" for step in self.steps for arm in self.arms)

    @property
    def flags(self):
        return {name: getattr(self, name) for name in self.FLAG_NAMES}

    @property
    def validator_flags(self):
        if self.emit:
            return {name: getattr(self, name) for name in ("chain", "turn", *TURN_VARIANTS)}
        if self.limb:
            return {"confirm": self.confirm, "chain": self.chain}
        if self.inner and self.confirm:
            return {"confirm": True}
        if self.pair or self.inner:
            return {}
        return {"outer": self.outer, "confirm": self.confirm, "stress": self.stress}

    def validators(self):
        # The remote worker only needs the CUDA sources. Load the validator locally.
        return import_module(Path(self.validator).stem)

    @classmethod
    def from_record(cls, record):
        return cls(**{name: record.get(name, False) for name in cls.FLAG_NAMES})

    def matches(self, record):
        # Older receipts predate some mode flags.
        return all(record.get(name, False) is value for name, value in self.flags.items())


def require(ok, reason):
    if not ok:
        raise RuntimeError(reason)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def sources(folder, *modes, **flags):
    return {name: digest(folder/name) for name in Trial(*modes, **flags).sources}


def fingerprint(report):
    # Match transport.save so the receipt can also be checked with shasum.
    raw = (json.dumps(report, indent=2, allow_nan=False)+"\n").encode()
    return hashlib.sha256(raw).hexdigest()


def worker(cutoff, attempt, *modes, **flags):
    """Run inside a fresh directory under the assignment watchdog."""
    trial = Trial(*modes, **flags)
    report = dict(attempt=attempt, command=trial.build, **trial.flags)

    def remaining():
        seconds = cutoff-time.time()
        require(seconds > 0, "worker deadline")
        return seconds

    def execute(label, command):
        (DIR/"stage").write_text(label)
        start = time.monotonic()
        job = subprocess.run(command, cwd=DIR, timeout=remaining(), capture_output=True, text=True)
        report[label+"_seconds"] = time.monotonic()-start
        report[label] = job.stdout
        report[label+"_stderr"] = job.stderr[-64000:]
        require(job.returncode == 0, f"{label} exited {job.returncode}")

    try:
        os.kill(int((DIR.parent/"armed").read_text()), 0)
        require(not any((DIR/f).exists() for f in trial.outputs), "stale device output")
        report["source"] = sources(DIR, **trial.flags)
        execute("version", ["nvcc", "--version"])
        execute("build", trial.build)
        execute("trial", ["./quartic"])
        (DIR/"stage").write_text("hashing")
        report["hashes"] = {}
        for name in trial.outputs:
            remaining()
            path = DIR/name
            require(path.stat().st_size == SIZE, "wrong output size for "+name)
            report["hashes"][name] = digest(path)
    except Exception as error:
        report["error"] = repr(error)
    temp = DIR/"result.tmp"
    temp.write_text(json.dumps(report, allow_nan=False))
    temp.replace(DIR/"result.json")


def scripts(prefix, encoded, cutoff, attempt, *modes, **flags):
    trial = Trial(*modes, **flags)
    arguments = ["-B", DRIVER, "--remote", str(cutoff-12), attempt]
    common = prefix+f"""
import zlib
os.kill(int((folder/"armed").read_text()), 0)
assert time.time() < {cutoff!r}
work = folder/"quartic-trial"
"""
    if trial.outer:
        arguments.append("--"+trial.mode)
        # The watchdog starts with a 100-second lease. Renew only while
        # the controller is supervising, never past the work cutoff.
        common += f"""
lease = folder/"lease.tmp"
lease.write_text(str(min({cutoff!r}, time.time()+95)))
lease.replace(folder/"lease")
"""
    setup = common+f"""
import bz2
work.mkdir()
for name, body in json.loads(bz2.decompress(base64.b64decode({encoded!r}))).items():
    (work/name).write_text(body)
with (work/"driver.log").open("wb") as log:
    proc = subprocess.Popen([sys.executable, *{arguments!r}],
                            cwd=work, stdin=subprocess.DEVNULL, stdout=log, stderr=log,
                            start_new_session=True, close_fds=True)
print("RUNNING", proc.pid)
"""
    poll = common+"""
result = work/"result.json"
if result.exists():
    print("RESULT "+base64.b64encode(zlib.compress(result.read_bytes())).decode())
elif not (work/"driver.log").exists():
    print("WAITING_FOR_DRIVER")
elif (work/"driver.log").stat().st_size:
    raise RuntimeError("quartic worker failed to start")
elif (work/"stage").exists():
    print("STAGE "+(work/"stage").read_text())
"""
    for code in (setup, poll):
        compile(code, "<Colab>", "exec")
    return setup, poll


def within_allowance(meter, endpoint, ceiling):
    return (bool(endpoint) and meter["count"] == 1 and meter["endpoints"] == [endpoint]
            and 0 <= meter["rate"] <= ceiling and meter["balance"] == 0)


def check_assignment(client, active):
    meter = client.meter()
    active.setdefault("meter_checks", []).append(meter)
    active["peak_rate"] = max(meter["rate"], active.get("peak_rate", 0))
    require(within_allowance(meter, active["endpoint"], active["ceiling"]),
            "unexpected T4 assignment, balance change or rate")


def replay(client, active, encoded, reserve):
    cutoff = active["deadline"]-reserve
    trial = Trial.from_record(active)
    setup, poll = scripts(client.prefix(active), encoded, cutoff, active["attempt"], **trial.flags)

    def remote(code):
        if active["zero_balance"]:
            check_assignment(client, active)
        # Colab.remote allows eight extra seconds for the CLI transport.
        seconds = min(24, int(cutoff-time.time())-9)
        require(seconds > 0, "work cutoff reached")
        return client.remote(active, code, seconds)

    require(time.time()+25 < cutoff, "insufficient time to start trial")
    try:
        require("RUNNING" in remote(setup), "worker did not start")
    except subprocess.TimeoutExpired:
        # The remote launch may already have succeeded. Never repeat it.
        print("Launch response timed out, checking the same worker", flush=True)
        active["launch_timeout"] = True
    last = None
    while time.time()+11 < cutoff:
        time.sleep(2)
        try:
            reply = remote(poll)
        except subprocess.TimeoutExpired:
            # Keep the original assignment, lease ceiling and work deadline.
            # The next poll rechecks the account and reads the same result.
            active["poll_timeouts"] = active.get("poll_timeouts", 0)+1
            print("Poll timed out, checking the same worker", flush=True)
            continue
        except ValueError as error:
            # Only the result poll is safe to repeat. Keep the original
            # worker and recheck the meter and cutoff before every retry.
            message = str(error)
            retries = active.get("poll_503_retries", 0)
            if (not message.startswith("Colab execution failed:") or
                    "HTTPError: 503 Server Error: Service Unavailable" not in message or retries >= 3):
                raise
            active["poll_503_retries"] = retries+1
            print("Poll returned HTTP 503, checking the same worker", flush=True)
            continue
        for line in reply.splitlines():
            if line == "WAITING_FOR_DRIVER":
                missing = active.get("missing_driver_polls", 0)+1
                active["missing_driver_polls"] = missing
                require(missing < 3, "driver missing on three polls after launch")
                print("Waiting for driver on the same assignment", flush=True)
            if line.startswith("RESULT "):
                require(time.time() < cutoff, "late T4 report")
                raw = zlib.decompress(base64.b64decode(line[7:], validate=True))
                report = json.loads(raw)
                active["report_sha256"] = fingerprint(report)
                active["received"] = time.time()
                return report
            if line.startswith("STAGE ") and line != last:
                print(line, flush=True)
                last = line
    raise TimeoutError("T4 trial reached its cutoff")


def supervised_zero_balance(client, run, initial, details, encoded, transport, hardware):
    """Use the same persisted assignment, watchdog and release protocol at zero balance."""
    budget = run/"budget.json"
    started = time.time()
    window = Trial.from_record(details).window
    active = dict(notebook=str(uuid.uuid4()), started=started, gpu="T4", initial_meter=initial,
                  deadline=started+window+transport.RELEASE_RESERVE, **details)
    ledger = dict(active=active, history=[], initial_balance=0, elapsed_estimate=0, metered=0)
    transport.save(budget, ledger)
    try:
        os.environ["COLAB_CLI_REQUEST_TIMEOUT"] = "45"
        try:
            active["endpoint"] = client.create(active)
        finally:
            os.environ["COLAB_CLI_REQUEST_TIMEOUT"] = "9"
        transport.save(budget, ledger)
        check_assignment(client, active)
        client.arm(active, *hardware)
        print("T4 assigned at", active["peak_rate"], "CU/hr, watchdog armed", flush=True)
        report = replay(client, active, encoded, transport.RELEASE_RESERVE)
        transport.save(run/"report.json", report)
    finally:
        # Preserve meter checks even when polling failed and release lags.
        # A failed write must still allow the supervisor to release the GPU.
        try:
            transport.save(budget, ledger)
        finally:
            transport.release(client, ledger, budget)
        meter = ledger["history"][-1]["release_meter"]
        print("Released, assignments", meter["count"], "CU/hr", meter["rate"], flush=True)


def references(*modes, **flags):
    trial = Trial(*modes, **flags)
    reference = trial.validators().expected(**trial.validator_flags)
    require(set(reference) == set(trial.outputs) and all(len(h) == 64 and len(bytes.fromhex(h)) == 32
            for h in reference.values()), "missing CPU references")
    for step in trial.steps:
        if trial.pair:
            for side in PARITIES:
                require(reference[f"{side}trace{step}"] == reference[f"{side}full{step}"],
                        f"inconsistent {side} CPU reference at step {step}")
            require(bytes.fromhex(reference[f"oddtrace{step}"]) != bytes.fromhex(reference[f"eventrace{step}"]),
                    f"identical odd and even CPU references at step {step}")
        else:
            require(len({reference[f"{arm}{step}"] for arm in trial.arms}) == 1, "inconsistent CPU reference")
    return reference


def package(*modes, **flags):
    trial = Trial(*modes, **flags)
    reference = references(**trial.flags)
    data = {name: (DIR/name).read_text() for name in trial.files}
    params = trial.validators().params
    if trial.pair:
        for side in PARITIES:
            data[PREFIX+side+"params.hpp"] = params(side)
            data[PREFIX+side+".cu"] = (f"#define QUARTIC_{side.upper()} 1\n"
                                        f'#include "{PREFIX}pair.cuh"\n')
    else:
        data[PARAMS] = params(**trial.validator_flags)
    if trial.limb and not trial.emit:
        for index, arm in enumerate(trial.arms):
            data[PREFIX+arm+".cu"] = (f"#define QUARTIC_LIMB {index}\n"
                                      f"#define qgpu {arm}_gpu\n"
                                      f'#include "{PREFIX}limbtrial.cuh"\n')
    require(set(data) == set(trial.sources) and all(isinstance(text, str) and text for text in data.values()),
            "missing source or parameters")
    encoded = base64.b64encode(bz2.compress(json.dumps(data).encode())).decode()
    scripts("", encoded, time.time()+trial.window, "test", **trial.flags)
    print("Payload bytes", len(encoded), flush=True)
    return data, reference, encoded


def inspect_run(run, *modes, **flags):
    from mersenne_native_t4 import transport, RATE

    trial = Trial(*modes, **flags)
    require((run/"budget.json").is_file(), "attempt has no assignment receipt")
    ledger = json.loads((run/"budget.json").read_bytes())
    require(ledger["active"] is None and len(ledger["history"]) == 1, "unresolved assignment")
    receipt, = ledger["history"]
    require(trial.matches(receipt), "wrong quartic receipt mode")
    require((run/"report.json").is_file(), "attempt ended without a CUDA report")
    initial = receipt["initial_meter"]
    meter = receipt["release_meter"]
    require(transport.idle(initial) and transport.idle(meter), "meter not idle")
    require(receipt["gpu"] == "T4" and receipt["attempt"] == run.name, "wrong assignment")
    require(receipt["started"] <= receipt["received"] <= receipt["started"]+trial.window
            and receipt["received"] <= receipt["released"], "invalid trial time")
    if receipt["zero_balance"]:
        checks = receipt["meter_checks"]
        require(initial["balance"] == meter["balance"] == 0 and receipt["ceiling"] == RATE and
                len(checks) >= 3 and all(within_allowance(m, receipt["endpoint"], RATE) for m in checks)
                and max(m["rate"] for m in checks) == receipt["peak_rate"],
                "zero-balance assignment outside allowance")
    else:
        require(initial["balance"] > 1 and 0 < receipt["peak_rate"] <= RATE, "invalid paid rate")
    report = json.loads((run/"report.json").read_bytes())
    require(trial.matches(report), "wrong quartic report mode")
    require(report["attempt"] == run.name and digest(run/"report.json") == receipt["report_sha256"],
            "wrong or altered report")
    folder = run/"source"
    require(sources(folder, **trial.flags) == report["source"] == receipt["source"] and
            digest(folder/trial.validator) == receipt["validator"], "archived source mismatch")
    if trial.dependencies:
        require({name: digest(folder/name) for name in trial.dependencies} == receipt["validator_dependencies"],
                "archived validator dependency mismatch")
    require(report["command"] == trial.build, "unexpected compiler command")
    print(report.get("trial", ""), flush=True)
    if "error" in report:
        print(report.get("build_stderr", "")[-3000:], report.get("trial_stderr", "")[-1500:])
        raise RuntimeError(report["error"])
    require(report["hashes"] == receipt["expected"] == references(**trial.flags), "GMP endpoint mismatch")
    visits = trial.validators().validate(report["trial"], **trial.validator_flags)
    require(visits is not False, "trial validation failed")
    print("PASS all", len(trial.outputs), "endpoint hashes, build and trial seconds",
          round(report["build_seconds"], 3), round(report["trial_seconds"], 3))
    print("Report", receipt["report_sha256"], "estimated and metered CU",
          round(ledger["elapsed_estimate"], 6), round(ledger["metered"], 6))
    return report, visits


def latest(base, attempt="", *modes, **flags):
    if not attempt:
        pointer = base/Trial(*modes, **flags).pointer
        require(pointer.exists(), "no archived quartic attempt")
        attempt = json.loads(pointer.read_bytes())["attempt"]
    require(uuid.UUID(attempt).hex == attempt, "invalid attempt ID")
    return base/attempt


def run_once(base, client, transport, *modes, **flags):
    import fcntl
    from mersenne_native_t4 import HARDWARE, RATE, supervised_t4

    trial = Trial(*modes, **flags)
    base.mkdir(mode=0o700, parents=True, exist_ok=True)
    with (base/"run.lock").open("a+") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        # All modes share this lock and recover each other's interrupted assignments.
        carry_trials = [Trial(chain=chain, **{name: True})
                        for name in CARRY_VARIANTS for chain in (False, True)]
        for previous_trial in (Trial(), Trial(outer=True), Trial(confirm=True), Trial(stress=True),
                               Trial(pair=True), Trial(inner=True), Trial(inner=True, confirm=True),
                               Trial(limb=True), Trial(limb=True, confirm=True), Trial(chain=True),
                               *carry_trials):
            if not (base/previous_trial.pointer).exists():
                continue
            previous = latest(base, **previous_trial.flags)/"budget.json"
            if previous.exists():
                ledger = json.loads(previous.read_bytes())
                if ledger["active"]:
                    transport.RATE_CEILING = RATE
                    transport.release(client, ledger, previous)
                    raise SystemExit("Recovered prior assignment. Run again for a new trial.")

        # Publish the attempt before preflight so a failure cannot reuse an old success.
        attempt = uuid.uuid4().hex
        run = base/attempt
        run.mkdir(mode=0o700)
        transport.save(base/trial.pointer, dict(attempt=attempt))
        print("Archive", run, flush=True)
        data, reference, encoded = package(**trial.flags)
        folder = run/"source"
        folder.mkdir()
        for name, text in data.items():
            (folder/name).write_text(text)
        for name in (trial.validator, *trial.dependencies):
            (folder/name).write_bytes((DIR/name).read_bytes())
        initial = client.meter()
        require(transport.idle(initial), "Colab account busy")
        zero_balance = initial["balance"] == 0
        details = dict(attempt=attempt, source=sources(folder, **trial.flags),
                       validator=digest(folder/trial.validator), expected=reference,
                       zero_balance=zero_balance, ceiling=RATE, **trial.flags)
        if trial.dependencies:
            details["validator_dependencies"] = {name: digest(folder/name) for name in trial.dependencies}
        transport.RATE_CEILING = RATE
        if zero_balance:
            supervised_zero_balance(client, run, initial, details, encoded, transport, HARDWARE["T4"])
        else:
            duration = trial.window+transport.RELEASE_RESERVE
            supervised_t4(client, run, duration, details,
                          lambda active: replay(client, active, encoded, transport.RELEASE_RESERVE))
        inspect_run(run, **trial.flags)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    variant = parser.add_mutually_exclusive_group()
    variant.add_argument("--outer", action="store_true", help="use the second row and five-arm trial")
    variant.add_argument("--confirm", action="store_true", help="use the 16-step five-arm confirmation trial")
    variant.add_argument("--stress", action="store_true", help="use the high-multiplier row and layout control")
    variant.add_argument("--pair", action="store_true", help="compare trace and full kernels on odd and even rows")
    variant.add_argument("--inner", action="store_true", help="compare four inner kernels on the 16-step row")
    variant.add_argument("--inner-confirm", action="store_true", help="repeat the four inner arms on a fresh row")
    variant.add_argument("--limb", action="store_true", help="compare control, aligned fields and limb products")
    variant.add_argument("--limb-confirm", action="store_true", help="repeat the three limb arms on a fresh row")
    variant.add_argument("--limb-chain", action="store_true", help="check 96 dependent squares on a fresh seed")
    for name, description in CARRY_VARIANTS.items():
        variant.add_argument("--"+name, action="store_const", dest="carry", const={name: True},
                             help=f"compare {description} on the 16-step input")
        variant.add_argument("--"+name+"-chain", action="store_const", dest="carry",
                             const={name: True, "chain": True}, help=f"compare {description} on the 96-step input")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--run", action="store_true", help="request one supervised T4 trial")
    mode.add_argument("--verify", nargs="?", const="", metavar="ATTEMPT", help="offline, defaults to latest")
    mode.add_argument("--status", action="store_true", help="read account balance and availability only")
    mode.add_argument("--remote", nargs=2, help=argparse.SUPPRESS)
    args = parser.parse_args()
    trial = Trial(args.outer, args.confirm or args.inner_confirm or args.limb_confirm, args.stress, args.pair,
                  args.inner or args.inner_confirm, args.limb or args.limb_confirm,
                  **(args.carry or {"chain": args.limb_chain}))
    if args.remote:
        return worker(float(args.remote[0]), args.remote[1], **trial.flags)
    require(__debug__, "run with assertions enabled")
    from mersenne_guarded_replay import RACE
    base = RACE/"cuda-quartic-96"
    if args.verify is not None:
        return inspect_run(latest(base, args.verify, **trial.flags), **trial.flags)
    if not args.run and not args.status:
        package(**trial.flags)
        return
    from mersenne_native_t4 import transport
    client = transport.Colab(NAME, "T4")
    if args.status:
        meter = client.meter()
        print("Balance", meter["balance"], "CU/hour", meter["rate"], "assignments", meter["count"],
              "idle", transport.idle(meter))
        return
    run_once(base, client, transport, **trial.flags)


if __name__ == "__main__":
    for sig in (signal.SIGTERM, signal.SIGHUP):
        signal.signal(sig, lambda *_: sys.exit(128))
    main()
