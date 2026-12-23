"""Compare a saved Colab LL endpoint to the existing CPU worker at exactly the same step."""

from datetime import datetime, timezone
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import signal
import subprocess
import sys
import tempfile
import time

from prmers_handoff import P, clone, cpu_header, digest, write_json

WIDTH = (P + 7) // 8
TARGET = 24000
ROOT = Path.home() / "Library/Application Support/eff-prime-search"
RECORD = ROOT / "colab-a100-dec09"
IMPORTER = Path(__file__).with_name("prmers-target-import.py")
CHECKPOINT = re.compile(rf"M{P} Iter# = (\d+) \[.*? Res64: ([0-9A-Fa-f]{{16}})\..*?Residue shift count = 0\.")
CHUNK = 1 << 20


def utc():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def checkpoint_info(path, directory, step, low):
    identity = digest(path)
    command = [sys.executable, "-B", str(IMPORTER), str(path), str(directory), identity]
    checked = subprocess.run(command, capture_output=True, text=True)
    if checked.returncode:
        raise ValueError("native size, type, checksum, shift, FFT or error counters failed verification")
    result = json.loads(checked.stdout)
    if result["step"] != step or result["low64"] != low or result["canonical_bytes"] != WIDTH:
        raise ValueError("native checkpoint does not match the logged iteration and Res64")
    return result


def capture(paths, saved, step, low):
    trouble = None
    # The CPU worker owns both rolling saves. Validate a private copy while it
    # continues writing or rotating its files.
    for source in dict.fromkeys((saved, *paths)):
        if cpu_header(source) != step:
            continue
        try:
            with tempfile.TemporaryDirectory(dir=saved.parent) as tmp:
                tmp = Path(tmp)
                snap = tmp / "state"
                clone(source, snap)
                info = checkpoint_info(snap, tmp, step, low)
                if source != saved:
                    os.link(snap, saved)
                return dict(info, source=str(source), snapshot=str(saved)), None
        except (OSError, ValueError, subprocess.SubprocessError) as exc:
            trouble = str(exc)
    return None, trouble


def compare(raw, receipt, cpu, step):
    manifest = json.loads(receipt.read_bytes())
    item = manifest["endpoint"]
    if (manifest["exponent"], item["step"], item["bytes"]) != (P, step, WIDTH):
        raise ValueError("Colab receipt has the wrong exponent, step or byte count")
    if raw.stat().st_size != WIDTH:
        raise ValueError("Colab residue has the wrong byte count")
    content, canonical = hashlib.sha256(), hashlib.sha256()
    same = True
    snapshot = Path(cpu["snapshot"])
    if digest(snapshot) != cpu["native_sha256"]:
        raise ValueError("CPU snapshot changed after validation")
    with raw.open("rb") as cloud, snapshot.open("rb") as native:
        native.seek(10)  # The validated Mlucas LL payload is already little-endian.
        low = cloud.read(8)[::-1].hex().upper()
        cloud.seek(0)
        for chunk in iter(lambda: cloud.read(CHUNK), b""):
            content.update(chunk)
            if native.read(len(chunk)) != chunk:
                same = False
        remaining = WIDTH
        while remaining:
            size = min(CHUNK, remaining)
            remaining -= size
            cloud.seek(remaining)
            canonical.update(cloud.read(size)[::-1])
    hashes = content.hexdigest(), canonical.hexdigest(), low
    if hashes != (item["little_sha256"], item["canonical_sha256"], item["low64"]):
        raise ValueError("Colab file disagrees with the digest or low 64 bits in its receipt")
    if same != (canonical.hexdigest() == cpu["canonical_sha256"]):
        raise ValueError("canonical digest and byte comparison give conflicting results")
    return {"status": "matched" if same else "disagreement", "bytes_compared": WIDTH,
            "full_residue_matches": same, "colab_canonical_sha256": hashes[1],
            "colab_little_sha256": hashes[0], "colab_low64": low, "cpu": cpu,
            "colab_receipt_sha256": digest(receipt)}


def run(root=ROOT, record=RECORD, step=TARGET, limit=6 * 3600, poll=15):
    record.mkdir(parents=True, exist_ok=True)
    status = record / f"cpu-crosscheck-{step}.json"
    saved = record / f"M{P}-{step}.mlucas"
    raw = record / f"M{P}-{step}.le"
    receipt = record / "ll-endpoint-receipt.json"
    cpu_dir = root / "mlucas"
    native = [cpu_dir / f"{prefix}{P}" for prefix in "pq"]
    paths = [root / "mlucas_export_archives" / f"p{P}.iter-{step}", cpu_dir / f"p{P}.iter-{step}", *native]
    with (record / f".cpu-crosscheck-{step}.lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            return 0
        start = utc()
        end = time.monotonic() + limit
        previous, cpu, trouble = None, None, None
        details = {}

        def publish(fields):
            write_json(status, {"exponent": P, "target_step": step, "started_utc": start, "wait_limit_seconds": limit,
                                "updated_utc": utc(), "pid": os.getpid(), **fields})

        try:
            while True:
                try:
                    stats = (cpu_dir / f"p{P}.stat").read_text(errors="replace")
                except FileNotFoundError:
                    stats = ""
                logged = {int(k): h.upper() for k, h in CHECKPOINT.findall(stats)}
                latest = max(logged, default=0)
                if cpu is None and step in logged:
                    cpu, trouble = capture(paths, saved, step, logged[step])
                ready = raw.is_file() and receipt.is_file()
                details = {"latest_cpu_logged_step": latest, "cpu_snapshot_verified": cpu is not None,
                           "local_colab_files_present": ready}
                if trouble:
                    details["last_cpu_read_error"] = trouble
                if cpu and ready:
                    result = compare(raw, receipt, cpu, step)
                    publish({**details, **result})
                    print(result["status"], f"M{P} at step {step}, {WIDTH} bytes compared", flush=True)
                    return 0 if result["status"] == "matched" else 1
                if not cpu and latest > step and all(cpu_header(path) > step for path in native):
                    reason = "CPU rolled both checkpoints past the target without an available validated snapshot"
                    publish({**details, "status": "unavailable", "reason": reason})
                    return 1
                if time.monotonic() >= end:
                    reason = f"wait limit of {limit} seconds reached before both inputs were available"
                    publish({**details, "status": "unavailable", "reason": reason})
                    return 1
                if previous != details:
                    publish({**details, "status": "waiting"})
                    previous = details.copy()
                time.sleep(min(poll, max(0, end - time.monotonic())))
        except (KeyboardInterrupt, OSError, KeyError, TypeError, ValueError) as exc:
            publish({**details, "status": "unavailable", "reason": str(exc) or "comparison interrupted"})
            return 1


if __name__ == "__main__":
    def stop(_sig, _frame):
        raise KeyboardInterrupt

    signal.signal(signal.SIGTERM, stop)
    sys.exit(run())
