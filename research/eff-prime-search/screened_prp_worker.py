"""Run a screened Mersenne PRP on the Mac GPU after its current factoring band."""
import argparse
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import re
import signal
import struct
import subprocess
import sys
import threading
import time
import zlib

import ll_terminal
import prime_public_result
import prmers_handoff as h
from tf_chain import native_active


def stock_result(row, p):
    if not isinstance(row, dict):
        return False
    try:
        res, full = row["res64"], row["res2048"]
        errors, fft = row["errors"]["gerbicz"], row["fft-length"]
        if (row["exponent"] != p or row["worktype"] != "PRP-3" or row["status"] not in ("C", "P")
                or row["shift-count"] != 0 or row["residue-type"] != 1 or row.get("factors")
                or row.get("known-factors") or not re.fullmatch("[0-9a-fA-F]{16}", res)
                or not re.fullmatch("[0-9a-fA-F]{512}", full) or full[-16:].lower() != res.lower()
                or (row["status"] == "P" and int(full, 16) != 1)
                or type(errors) is not int or errors < 0 or type(fft) is not int or fft < 1
                or row["program"]["name"] != "prmers" or row["program"]["version"] != h.RELEASE
                or row["os"] != {"os": "macOS", "architecture": "arm64"}):
            return False
        fields = [p, "PRP", "", "", res.lower(), full.lower(), "0_3_1", fft, f"gerbicz:{errors}",
                  "prmers", h.RELEASE, "", "", "macOS", "arm64", row["timestamp"]]
        crc = zlib.crc32(";".join(map(str, fields)).encode())
        return row["checksum"] == {"version": 1, "checksum": f"{crc:08X}"}
    except (KeyError, TypeError, ValueError):
        return False


def agreed_report(stage, p, common):
    row = h.read_json(stage / f"{p}_prp_result.json")
    if stock_result(row, p) and any(other == row for other in common.rows(stage / "results.txt")):
        return row
    return None


def checked_proof(stage, p, row, verifier):
    proof = row.get("proof")
    if not isinstance(proof, dict):
        raise ValueError("the native result has no PRP proof")
    power = proof.get("power")
    if (type(power) is not int or not 1 <= power <= 12 or proof.get("version") != 2
            or proof.get("hashsize") != 64):
        raise ValueError("invalid native proof metadata")
    path = stage / "proof" / f"{p}-{power}.proof"
    with path.open("rb") as src:
        if hashlib.file_digest(src, "md5").hexdigest() != proof.get("md5"):
            raise ValueError("proof file differs from the stock result")
    checked = verifier(path, p)
    if (checked["proof_power"] != power or checked["normalized_res64"].upper() != row["res64"].upper()
            or checked["normalized_res2048"].upper() != row["res2048"].upper()
            or checked["base3_fermat_test_passed"] != (row["status"] == "P")):
        raise ValueError("verified proof differs from the stock classification or residue")
    return checked


def checkpoint_step(path, p, minimum, expected_size):
    """Validate the exact release format, including the on-disk CRC, before resuming."""
    try:
        with path.open("rb") as src:
            if os.fstat(src.fileno()).st_size != expected_size:
                return None
            header = src.read(36)
            v, exp, mode, backend, step, elapsed, block, good = struct.unpack("<IIIIIdII", header)
            if ((v, exp, mode, backend, block) != (4, p, 1, 1, 64) or not math.isfinite(elapsed)
                    or elapsed < 0 or not minimum <= good <= step <= p):
                return None
            crc, remaining = zlib.crc32(header), expected_size - 40
            while remaining:
                raw = src.read(min(4 << 20, remaining))
                if not raw:
                    return None
                crc = zlib.crc32(raw, crc)
                remaining -= len(raw)
            last = src.read(4)
            return step if last == struct.pack("<I", (~crc & 0xffffffff) ^ 0xa23777ac) else None
    except FileNotFoundError:
        return None


def restore(stage, p, origin, size):
    native = stage / f"m_{p}.ckpt"
    minimum = origin["verified_step"]
    for path in (native, native.with_suffix(".ckpt.old"), stage / "qualified-origin.ckpt"):
        step = checkpoint_step(path, p, minimum, size)
        if step is None:
            continue
        if (path.name == "qualified-origin.ckpt" or step == origin["live_step"]) and h.digest(path) != origin["native_sha256"]:
            continue
        if path != native:
            temporary = stage / ".restore.ckpt"
            temporary.unlink(missing_ok=True)
            h.clone(path, temporary)
            os.replace(temporary, native)
        return step
    raise ValueError("no valid PRP restart at or beyond the independently checked seed")


def release(stage, reason):
    if not (stage / "gpu-released.json").exists():
        h.write_json(stage / "gpu-released.json", {"utc": ll_terminal.utc(), "reason": reason})


def retire_public(stage, p, report):
    h.write_json(stage / "determination.json", {"exponent": p, **report["evidence"],
                 "source": report["url"], "source_sha256": report["document_sha256"], "utc": ll_terminal.utc()})
    release(stage, "PrimeNet published a verifiable divisor or independently matching Lucas–Lehmer results")


def flag_positive(stage, row):
    path = stage / "possible-prime.json"
    if row["status"] == "P" and not path.exists():
        h.write_json(path, {"first_observed_utc": ll_terminal.utc(), "stock_result": row,
                           "action": "Notify GIMPS privately with the original discovery files."})
        print(f"Base-3 probable-prime result for M{row['exponent']}. Original discovery files retained.", flush=True)


def finish(stage, p, row, lockfd, stop, fft_k=h.CPU_FFT_K, threads=h.CPU_THREADS):
    flag_positive(stage, row)
    h.write_json(stage / "stock-terminal.json", row)
    release(stage, "native GPU computation and proof generation finished")
    if row["status"] == "C":
        from verify_prp_proof import verify
        try:
            proof = checked_proof(stage, p, row, verify)
        except (OSError, ValueError) as error:
            h.write_json(stage / "proof-review.json", {"error": str(error), "utc": ll_terminal.utc()})
        else:
            h.write_json(stage / "determination.json", {"exponent": p, "status": "verified_fermat_composite",
                         "verification": proof, "utc": ll_terminal.utc()})
            return
    if stop.is_set():
        return
    cpu = stage.parent / "mlucas"
    check = ll_terminal.run_cpu_confirmation(stage, p, row, cpu / "Mlucas", cpu / "mlucas.cfg", fft_k,
                                             threads, lockfd, stop.is_set, stop.wait)
    if check:
        result = "deterministic_ll_prime" if check["residue"]["zero"] else "deterministic_ll_composite"
        h.write_json(stage / "determination.json", {"exponent": p, "status": result, "cpu": check,
                     "stock_status": row["status"], "utc": ll_terminal.utc()})
        if check["residue"]["zero"] and not (stage / "possible-prime.json").exists():
            h.write_json(stage / "possible-prime.json", {"first_observed_utc": ll_terminal.utc(),
                         "action": "Notify GIMPS privately with the independently checked Lucas–Lehmer zero.",
                         "cpu": check})


def native_run(stage, p, stock, start, lockfd, stop):
    if (stage / "worktodo.txt").exists():
        raise ValueError("unexpected extra assignment in the explicit one-exponent PRP directory")
    policy = ('(version 1)(allow default)(deny network*)(deny file-write*)'
              '(allow file-write* (subpath ' + json.dumps(str(stage)) + ')(literal "/dev/null")(literal "/dev/tty"))')
    args = ["/usr/bin/sandbox-exec", "-p", policy, stock, str(p), "-prp", "-engine-marin", "-glblock", "64",
            "-checklevel", "32", "-proof", "7", "-d", "0", "-t", "14400", "-f", stage]
    log = stage / "production.log"
    with log.open("ab", buffering=0) as sink, log.open("rb") as output:
        output.seek(sink.tell())
        with subprocess.Popen(args, cwd=stage, stdin=subprocess.DEVNULL, stdout=sink, stderr=subprocess.STDOUT,
                              pass_fds=(lockfd,)) as child:
            pending = b""
            matched = False
            public_report = None
            next_public_check = time.monotonic() + 60
            def observe():
                nonlocal pending, matched
                if not matched:
                    pending += output.read()
                    first = re.search(rb"\bIter: (\d+)\b", pending)
                    if first:
                        if int(first[1]) != start or b"Resuming from a checkpoint." not in pending:
                            raise RuntimeError("native test resumed at an unexpected step")
                        matched = True
                        h.write_json(stage / "active.json", {"exponent": p, "pid": child.pid,
                                     "resumed_at": start, "check_interval": 2048, "utc": ll_terminal.utc()})
                row = h.read_json(stage / f"{p}_prp_result.json")
                if stock_result(row, p):
                    flag_positive(stage, row)
            try:
                while child.poll() is None and not stop.is_set():
                    observe()
                    if time.monotonic() >= next_public_check and not (stage / "possible-prime.json").exists():
                        public_report = prime_public_result.lookup(stage, p)
                        if public_report:
                            break
                        next_public_check = time.monotonic() + 60
                    stop.wait(3)
            finally:
                if child.poll() is None:
                    child.send_signal(signal.SIGINT)
                child.wait()
            observe()
            if not public_report and not stop.is_set() and (not matched or child.returncode not in (0, 1)):
                raise RuntimeError(f"unexpected stock PRP exit {child.returncode}")
            return public_report


def supervise(stage, p, stop):
    root = stage.parent
    common = h.tool_module(root / "mfakto-78/followup.py")
    with (stage / "worker.lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            return 75
        if (stage / "determination.json").is_file():
            release(stage, "determination already recorded")
            return 0
        row = agreed_report(stage, p, common)
        if not row:
            origin = h.read_json(stage / "independent-prefix.json")
            fresh = h.read_json(stage / "fresh.json")
            if not origin or not fresh or origin["exponent"] != p or origin["native_sha256"] != fresh["checkpoint_sha256"]:
                raise ValueError("missing independently qualified original checkpoint")
            last = None
            while not stop.is_set():
                report = None if (stage / "possible-prime.json").exists() else prime_public_result.lookup(stage, p)
                if report:
                    retire_public(stage, p, report)
                    return 0
                gate, detail = h.factor_gate(root, 77, common)
                if (gate, detail) != last:
                    last = gate, detail
                    h.write_json(stage / "gate.json", {"prior_exponent": h.P, "state": gate, "detail": detail,
                                 "utc": ll_terminal.utc()})
                if ((stage / "queue.json").is_file() and gate in ("ready", "factor")
                        and not any(native_active(root / f"mfakto-{b}") for b in range(77, 81))):
                    break
                stop.wait(30)
            if stop.is_set():
                return 75
            stockdir = root / "prmers-ll"
            if any(h.digest(stockdir / name) != expected for name, expected in h.RUNTIME.items()):
                raise ValueError("stock binary or dependency differs from the qualified release")
            start = restore(stage, p, origin, fresh["native_bytes"])
            report = native_run(stage, p, stockdir / "prmers", start, lock.fileno(), stop)
            row = agreed_report(stage, p, common)
            if not row and report and not (stage / "possible-prime.json").exists():
                retire_public(stage, p, report)
                return 0
        if row:
            finish(stage, p, row, lock.fileno(), stop)
        elif not stop.is_set():
            raise RuntimeError("stock PRP ended before it published matching terminal results")
    return 75 if stop.is_set() else 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", type=Path)
    args = parser.parse_args()
    stop = threading.Event()
    signal.signal(signal.SIGTERM, lambda *_: stop.set())
    signal.signal(signal.SIGINT, lambda *_: stop.set())
    sys.exit(supervise(args.stage.resolve(), 332268407, stop))
