"""Preserve a stock LL endpoint and confirm a reported prime from the original seed."""

from datetime import datetime, timezone
import filecmp
import hashlib
import importlib
import json
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
import tempfile

import prmers_handoff as h


MLUCAS_SHA = "8d2999fb1546a00e88ab4e110c98d23fc1511e62bd22b1f4e32f2d88c8849e6b"


def utc():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def sync_dir(path):
    fd = os.open(path, os.O_RDONLY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def fingerprint(raw):
    return {"bytes": len(raw), "canonical_sha256": hashlib.sha256(raw).hexdigest(),
            "low64": f"{int.from_bytes(raw[-8:], 'big'):016X}", "zero": raw.count(0) == len(raw)}


def read_evidence(run, p):
    folder = run / "terminal-evidence"
    record = h.read_json(folder / "receipt.json")
    if not folder.exists():
        return None
    if not isinstance(record, dict) or (record.get("exponent"), record.get("step")) != (p, p - 2):
        raise ValueError("invalid terminal evidence manifest")
    raw = (folder / f"expected-{p-2}.bin").read_bytes()
    if len(raw) != (p+7)//8 or fingerprint(raw) != record["residue"]:
        raise ValueError("terminal residue differs from its manifest")
    if h.digest(folder / f"llunsafe_m_{p}.ckpt") != record["native_sha256"]:
        raise ValueError("archived native checkpoint differs from its manifest")
    first = h.read_json(folder / f"{p}_ll_result.json")
    if (first if h.terminal_row(first, p) else None) != record["first_stock_result"]:
        raise ValueError("archived first stock report differs from its manifest")
    return record


def preserve(run, p, decoder):
    """Called with the GPU stopped and the terminal save committed, before native cleanup."""
    name = f"llunsafe_m_{p}.ckpt"
    checkpoint = run / name
    native_sha = h.digest(checkpoint)
    prior = read_evidence(run, p)
    if prior:
        if prior["native_sha256"] != native_sha:
            raise ValueError("terminal native checkpoint changed")
        return prior
    with tempfile.TemporaryDirectory(dir=run) as tmp:
        stage = Path(tmp)
        os.link(checkpoint, stage / name)
        subprocess.run([decoder, "extract", str(p), stage / name, stage],
                       check=True, stdout=subprocess.DEVNULL)
        final = stage / f"expected-{p-2}.bin"
        raw = final.read_bytes()
        if len(raw) != (p+7)//8:
            raise ValueError("wrong decoded terminal residue size")
        result = run / f"{p}_ll_result.json"
        if result.exists():
            shutil.copyfile(result, stage / result.name)
        reported = h.read_json(stage / result.name)
        record = {"exponent": p, "step": p-2, "captured_utc": utc(),
                  "native_sha256": native_sha, "residue": fingerprint(raw),
                  "first_stock_result": reported if h.terminal_row(reported, p) else None}
        h.write_json(stage / "receipt.json", record)
        for path in stage.iterdir():
            with path.open("rb") as stream:
                os.fsync(stream.fileno())
        sync_dir(stage)
        os.rename(stage, run / "terminal-evidence")
        sync_dir(run)
    return record


def disposition(row, evidence):
    if evidence:
        value = evidence["residue"]
        for report in (row, evidence.get("first_stock_result")):
            if report and ((report["status"] == "P") != value["zero"] or
                           report["res64"].upper() != value["low64"]):
                return "conflicting_terminal_evidence"
    elif row["res64"] == "0000000000000000" and row["status"] == "C":
        return "conflicting_terminal_evidence"
    return "prime_report_pending_confirmation" if row["status"] == "P" else "composite"


def final_line(stats, p):
    pattern = rf"^\[[^\n]+\] M{p} Iter# = {p-2} \[\s*100\.00% complete\].*?Res64: ([0-9A-F]{{16}})\..*?Residue shift count = 0\.$"
    return re.search(pattern, stats, re.MULTILINE)


def audit_cpu(work, p, fft_k):
    """Replay the last CPU checkpoint using two GMP reductions and compare the entire result."""
    import ll_prefix
    stats = (work / f"p{p}.stat").read_text()
    last = final_line(stats, p)
    marker = "no restart file found...starting run from scratch."
    if not last or marker not in stats[:last.start()]:
        raise ValueError("missing independent from-scratch start or final CPU iteration")
    path = work / f"p{p}"
    native_sha = h.digest(path)
    step, little = importlib.import_module("prmers-target-import").read_state(path, native_sha, p, fft_k)
    checkpoint_low = f"{int.from_bytes(little[:8], 'little'):016X}"
    if (not p-2-1000 <= step <= p-2 or
            not re.search(rf"M{p} Iter# = {step} \[.*?Res64: {checkpoint_low}\..*?Residue shift count = 0\.", stats)):
        raise ValueError("retained CPU checkpoint has no matching final-interval log entry")
    import gmpy2
    value = ll_prefix.calculate(p, p-2, start=step, seed=gmpy2.mpz.from_bytes(little, "little"))
    raw = value.to_bytes((p+7)//8, "big")
    info = fingerprint(raw)
    native_prime = re.search(rf"^M{p} is a (?:known MERSENNE PRIME\.|\(probable\) new MERSENNE PRIME!!!)$",
                             stats[last.end():], re.MULTILINE)
    native_composite = f"M{p} is not prime." in stats[last.end():]
    if (last[1] != info["low64"] or bool(native_prime) != info["zero"] or native_composite == info["zero"]):
        raise ValueError("Mlucas and independent final-interval replay disagree")
    final = work / "final-residue.be"
    with tempfile.NamedTemporaryFile(dir=work) as temporary:
        temporary.write(raw)
        temporary.flush()
        os.fsync(temporary.fileno())
        try:
            os.link(temporary.name, final)
        except FileExistsError:
            if final.read_bytes() != raw:
                raise ValueError("independent final residue changed") from None
    return {"exponent": p, "step": p-2, "residue": info, "cpu_checkpoint_step": step,
            "cpu_checkpoint_sha256": native_sha, "stats_sha256": h.digest(work / f"p{p}.stat")}


def run_cpu_confirmation(stage, p, stock_result, binary, cfg, fft_k, threads, lockfd, stopped, wait):
    """Start once in a fresh directory, then resume only that independent CPU computation."""
    if h.digest(binary) != MLUCAS_SHA:
        raise ValueError("independent Mlucas executable differs from the audited release")
    work = stage / "independent-ll"
    if not work.exists():
        with tempfile.TemporaryDirectory(dir=stage) as tmp:
            pending = Path(tmp)
            shutil.copyfile(cfg, pending / "mlucas.cfg")
            (pending / "mlucas.ini").write_text("CheckInterval=1000\n")
            (pending / "worktodo.txt").write_text(f"Test={p}\n")
            h.write_json(pending / "origin.json", {"exponent": p, "seed": 4, "start_step": 0,
                         "fft_k": fft_k, "binary_sha256": MLUCAS_SHA, "created_utc": utc(),
                         "stock_result": stock_result})
            sync_dir(pending)
            os.rename(pending, work)
            sync_dir(stage)
    origin = json.loads((work / "origin.json").read_bytes())
    if ((origin["exponent"], origin["seed"], origin["start_step"], origin["fft_k"], origin["binary_sha256"]) !=
            (p, 4, 0, fft_k, MLUCAS_SHA) or origin["stock_result"] != stock_result):
        raise ValueError("independent run origin differs from the discovery record")
    stats_path = work / f"p{p}.stat"
    if not stats_path.exists() or not final_line(stats_path.read_text(), p):
        if stopped():
            return
        if (work / "worktodo.txt").read_text().strip() != f"Test={p}":
            raise ValueError("independent assignment missing or changed")
        with (work / "native.log").open("ab", buffering=0) as log:
            args = ["/usr/bin/nice", "-n", "10", str(binary), "-fft", f"{fft_k}K", "-shift", "0",
                    "-nthread", str(threads)]
            with subprocess.Popen(args, cwd=work, stdin=subprocess.DEVNULL, stdout=log,
                                  stderr=subprocess.STDOUT, pass_fds=(lockfd,)) as child:
                try:
                    while child.poll() is None:
                        if stopped():
                            return
                        wait(5)
                finally:
                    if child.poll() is None:
                        child.send_signal(signal.SIGINT)
                    child.wait()
                if child.returncode:
                    raise RuntimeError(f"independent Mlucas exited {child.returncode}")
    return audit_cpu(work, p, fft_k)


def confirm(stage, terminal, binary, cfg, fft_k, threads, lockfd, stopped, wait):
    p = terminal["exponent"]
    check = run_cpu_confirmation(stage, p, terminal["stock_ll_result"], binary, cfg, fft_k, threads,
                                 lockfd, stopped, wait)
    if check is None:
        return
    work = stage / "independent-ll"
    same = None
    try:
        run = stage / "production"
        evidence = read_evidence(run, p)
        if evidence:
            saved = run / "terminal-evidence" / f"expected-{p-2}.bin"
            same = filecmp.cmp(saved, work / "final-residue.be", shallow=False)
            if same != (evidence["residue"] == check["residue"]):
                raise ValueError("full GPU/CPU comparison and fingerprints disagree")
            check["bytes_compared"] = check["residue"]["bytes"]
    except (OSError, ValueError, KeyError, TypeError) as exc:
        same = None
        check["gpu_evidence_error"] = str(exc)
    check.update(checked_utc=utc(), gpu_full_residue_agrees=same)
    if (check["residue"]["zero"] and same and terminal["disposition"] == "prime_report_pending_confirmation"):
        check["status"] = "locally_confirmed_prime"
    elif check["residue"]["zero"]:
        check["status"] = "cpu_prime_requires_review"
    else:
        check["status"] = "cpu_composite_requires_review"
    h.write_json(work / "confirmation.json", check)
    return check
