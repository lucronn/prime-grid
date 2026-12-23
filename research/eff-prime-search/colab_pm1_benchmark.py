"""Benchmark an installed stock PrMers on an existing NVIDIA host (requires gmpy2).

Keep pm1_compare_fresh.py beside this file.
  python3 colab_pm1_benchmark.py /opt/prmers/prmers /data/export.json --output /tmp/pm1-run

The two native runs share --seconds (default 1800). Each starts in an empty
directory. Exponentiation time is the interval between the first and last
PrMers progress readings, including Gerbicz checks. Native wall time includes
GPU initialization and residue export.
The independent GMP checks are timed separately.
"""

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
import signal
import subprocess
import sys
import time

import gmpy2 as g
import pm1_compare_fresh as fresh


CONTROL = 1_000_151
FACTOR = 2_000_303
TARGET = 344_700_023


def reference_for(path, exponent):
    reference = json.loads(path.read_bytes())
    if (reference.get("source_program", {}).get("name") != "Mlucas"
            or reference.get("exponent") != exponent or reference.get("B1") != fresh.BOUND
            or reference.get("gcd") != 1
            or reference.get("mlucas_exponent_over_fresh_prmers") != fresh.MULTIPLIER
            or reference.get("residue_bytes") != (exponent + 7) // 8
            or not re.fullmatch(r"[0-9a-f]{64}", reference.get("residue_sha256_be", ""))):
        raise ValueError(f"Expected a verified Mlucas B1={fresh.BOUND} export for p={exponent}")
    return reference


def log_metrics(log):
    adapters = re.findall(r"^\[Backend Aevum\] engine::Reg adapter active,.*$", log, re.M)
    adapter = adapters[-1] if adapters else None
    fields = {}
    if adapter:
        fields = dict(part.split("=", 1) for part in adapter.split(" | ")[1:] if "=" in part)
    elapsed = re.search(r"^Elapsed time = ([0-9.]+) s\.", log, re.M)
    progress = re.findall(r"\[P-1 stage 1 p=\d+\] Progress: (0\.00|100\.00)%.*? Elapsed: ([0-9.]+)s", log)
    loop = None
    if progress and progress[0][0] == "0.00" and progress[-1][0] == "100.00":
        loop = round(float(progress[-1][1]) - float(progress[0][1]), 3)
    return {"backend": fields.get("backend"), "registers": fields.get("regs"),
            "plan": fields.get("plan"), "adapter": adapter,
            "stage1_elapsed_seconds": float(elapsed[1]) if elapsed else None,
            "exponentiation_seconds": loop}


def check_control(save):
    if save.stat().st_size > (CONTROL + 3) // 4 + 2048:
        raise ValueError("Oversized positive-control resume file")
    fields = {}
    for field in save.read_bytes().strip().split(b";"):
        if field.strip():
            key, sep, value = field.strip().partition(b"=")
            if not sep or key in fields:
                raise ValueError("Malformed positive-control resume file")
            fields[key] = value
    modulus = (g.mpz(1) << CONTROL) - 1
    exponent = 2 * CONTROL * math.lcm(*range(1, 62))
    expected = g.powmod(3, exponent, modulus)
    checksum = 61 * (modulus % fresh.CHECKSUM_MODULUS) * (expected % fresh.CHECKSUM_MODULUS) % fresh.CHECKSUM_MODULUS
    metadata = {b"METHOD": b"P-1", b"PROGRAM": b"PrMers", b"N": f"2^{CONTROL}-1".encode(),
                b"B1": b"61", b"X0": b"0x3", b"CHECKSUM": str(checksum).encode()}
    if (any(fields.get(key) != value for key, value in metadata.items())
            or not re.fullmatch(rb"0x[0-9A-Fa-f]+", fields.get(b"X", b""))
            or g.mpz(fields[b"X"][2:], 16) != expected or g.gcd(expected - 1, modulus) != FACTOR):
        raise ArithmeticError("Positive-control residue or checksum differs from GMP")
    return {"status": "matched", "factor": FACTOR,
            "prmers_sha256_be": hashlib.sha256(expected.to_bytes((CONTROL + 7) // 8, "big")).hexdigest()}


def verify_outputs(folder, exponent, bound, reference, returncode):
    result = json.loads((folder / f"{exponent}_pm1_stage1_result.json").read_bytes())
    status = result.get("status")
    if (result.get("exponent") != exponent or result.get("b1") != bound
            or result.get("worktype") != "PM1" or result.get("b2", 0) != 0
            or result.get("program", {}).get("name") != "prmers"
            or result.get("errors", {}).get("gerbicz") != 0 or status not in ("F", "NF")
            or returncode not in ((0, 1) if status == "NF" else (0,))):
        raise ValueError("Native stage-one result, Gerbicz error count or exit code is invalid")
    save = folder / f"resume_p{exponent}_B1_{bound}.save"
    if exponent == CONTROL:
        if status != "F" or str(FACTOR) not in result.get("factors", []):
            raise ArithmeticError(f"Positive control missed factor {FACTOR}")
        return check_control(save)
    comparison = fresh.compare(save, exponent, reference)
    # A divisor of X-1 also divides X^k-1 for the positive exponent adjustment k.
    if status != "NF" or result.get("factors"):
        raise ArithmeticError("Native factor report conflicts with the verified Mlucas GCD")
    return comparison


def run_stage(binary, folder, stage, budget, device, reference):
    exponent, bound = stage["exponent"], stage["B1"]
    folder.mkdir()
    command = [str(binary), str(exponent), "-aevum", "-pm1", "-b1", str(bound),
               "-b2", "0", "-resume", "-d", str(device), "-f", str(folder)]
    stage["command"] = command
    env = os.environ.copy()
    env.pop("PRMERS_PM1_AEVUM_BASE3", None)  # The benchmark uses the stock default arithmetic.
    start = time.monotonic()
    logfile = folder / "native.log"
    try:
        with logfile.open("xb") as out:
            child = subprocess.Popen(command, cwd=folder, env=env, stdin=subprocess.DEVNULL,
                                     stdout=out, stderr=subprocess.STDOUT, start_new_session=True)
            try:
                stage["returncode"] = child.wait(timeout=max(0, budget - (time.monotonic() - start)))
            except BaseException:
                try:
                    os.killpg(child.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                child.wait()
                raise
    finally:
        stage["native_wall_seconds"] = time.monotonic() - start
        if logfile.exists():
            stage.update(log_metrics(logfile.read_text(errors="replace")))
    if stage["backend"] not in ("CUDA", "OpenCL") or stage["registers"] != "11":
        raise ValueError("Native log does not confirm a normal 11-register Aevum CUDA or OpenCL run")
    verification = time.monotonic()
    try:
        stage["comparison"] = verify_outputs(folder, exponent, bound, reference, stage["returncode"])
    finally:
        stage["verification_seconds"] = round(time.monotonic() - verification, 3)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("binary", type=Path, help="installed PrMers executable with Aevum plugins available")
    parser.add_argument("export", type=Path, help="trusted Mlucas export.json for M344700023 at B1=10000")
    parser.add_argument("--output", required=True, type=Path, help="new directory for both runs and report.json")
    parser.add_argument("--seconds", type=int, default=1800, help="combined native wall budget in seconds")
    parser.add_argument("--device", type=int, default=0, help="PrMers device ID (default 0)")
    args = parser.parse_args()
    binary, output = args.binary.resolve(), args.output.resolve()
    if not binary.is_file() or not os.access(binary, os.X_OK) or args.seconds <= 0 or args.device < 0:
        parser.error("Provide an executable, positive wall budget and nonnegative device ID")
    reference = reference_for(args.export, TARGET)
    output.mkdir(parents=True)
    binary_digest = hashlib.sha256()
    with binary.open("rb") as source:
        for block in iter(lambda: source.read(1 << 20), b""):
            binary_digest.update(block)
    report = {"native_budget_seconds": args.seconds, "reference_sha256_be": reference["residue_sha256_be"],
              "binary": str(binary), "binary_sha256": binary_digest.hexdigest(), "stages": [], "status": "running"}
    report_path = output / "report.json"
    print(f"Benchmark output: {output}", flush=True)
    start = time.monotonic()

    def stop(signum, frame):
        raise KeyboardInterrupt(signal.Signals(signum).name)

    old_handlers = {sig: signal.signal(sig, stop) for sig in (signal.SIGTERM, signal.SIGHUP)}
    try:
        for name, exponent, bound in (("positive", CONTROL, 61), ("target", TARGET, fresh.BOUND)):
            stage = {"exponent": exponent, "B1": bound, "directory": name}
            remaining = args.seconds - sum(s["native_wall_seconds"] for s in report["stages"])
            if remaining <= 0:
                raise TimeoutError("Combined native wall budget exhausted")
            report["stages"].append(stage)
            run_stage(binary, output / name, stage, remaining, args.device, reference)
            report_path.write_text(json.dumps(report, indent=2) + "\n")
        report["status"] = "matched"
    except (Exception, KeyboardInterrupt) as error:
        report.update(status="failed", error=f"{type(error).__name__}: {error}")
    finally:
        for sig, handler in old_handlers.items():
            signal.signal(sig, handler)
        report["total_native_wall_seconds"] = round(sum(s.get("native_wall_seconds", 0)
                                                       for s in report["stages"]), 3)
        report["total_wall_seconds"] = round(time.monotonic() - start, 3)
        report_path.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))
    return 0 if report["status"] == "matched" else 1


if __name__ == "__main__":
    sys.exit(main())
