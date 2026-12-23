"""Resume a finite, whole-band Mlucas P−1 stage two from verified stage-one output."""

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
import tempfile
import time


ROOT = Path.home() / "Library/Application Support/eff-prime-search"
# The same JSON reader and exact modular divisor check serve the other factor workers.
sys.path.insert(0, str(ROOT / "mfakto-78"))
from followup import PM_FACTOR, rows, verified_factor

P = 344700023
B1 = 10000
B2 = 500000
FIRST = "pminus1-b10000"
SECOND = "pminus1-b10000-b500000"
STAMP = re.compile(r"\d{4}-\d\d-\d\d \d\d:\d\d:\d\d UTC")
PROGRAM = {"name": "Mlucas", "version": "21.0.2"}
PLAN = "Using B2_start = 45454, B2 = 500000, Bigstep = 210, M = 1"
FINAL_Q = 500220
RELOCATION = 11


def native_nf(row, p, fft, bound):
    expected = {"status": "NF", "exponent": p, "worktype": "P-1", "fft-length": fft,
                "B1": B1, "B2": bound, "program": PROGRAM}
    return (all(type(row.get(k)) is type(v) and row[k] == v for k, v in expected.items()) and
            isinstance(row.get("timestamp"), str) and STAMP.fullmatch(row["timestamp"]) and
            row.get("factors", []) == [] and
            (row.get("partial-stage-2", False) is False if bound else "partial-stage-2" not in row))


def logged_nf(directory, p, fft, bound):
    stat = directory / f"p{p}.stat"
    results = [row for row in rows(directory / "results.txt") if native_nf(row, p, fft, bound)]
    if not results or not stat.exists():
        return None
    data = stat.read_text(errors="replace")
    if bound:
        # A new native invocation appends to the same stat file. In 21.0.2
        # a restart from the last .s2 can emit NF without the stage-two GCD.
        data = data.rsplit(f"Restarting M{p} at iteration = ", 1)[-1]
        markers = (PLAN, f"M{p} S2 at q = {FINAL_Q} [100.00% complete]",
                   "Stage 2 done;", "Taking GCD...", "Stage 2: No factor found.")
    else:
        markers = ("Stage 1: No factor found.",)
    for marker in markers:
        _, present, data = data.partition(marker)
        if not present:
            return None
    for line in data.splitlines(keepends=True):
        if line.startswith("{") and line.endswith("\n"):
            try:
                row = json.loads(line)
            except ValueError:
                continue
            if row in results:
                return row
    return None


def find_factor(root, p):
    own = root / SECOND
    retained = own / "verified-factor.json"
    if retained.exists():
        row = json.loads(retained.read_text())
        q = verified_factor(row.get("factor"), p)
        if q and row.get("exponent") == p:
            return q, root / row["source"]
        raise ValueError(f"invalid retained factor receipt {retained}")
    tf_pattern = re.compile(rb"M" + str(p).encode() + rb" has a factor:\s*(\d+)\b")
    folders = [(root / FIRST, "results.txt", PM_FACTOR), (own, "results.txt", PM_FACTOR)]
    folders += [(root / f"mfakto-{high}", "results.json.txt", tf_pattern) for high in range(77, 81)]
    for folder, result, pattern in folders:
        path = folder / result
        for row in rows(path):
            if row.get("exponent") == p and isinstance(row.get("factors"), list):
                for item in row["factors"]:
                    q = verified_factor(item, p)
                    if q:
                        return q, path
        for filename in ("production.log", "native.log", "background.log"):
            path = folder / filename
            try:
                with path.open("rb") as stream:
                    for line in stream:
                        match = pattern.search(line)
                        if match and line.endswith(b"\n"):
                            q = verified_factor(match[1], p)
                            if q:
                                return q, path
            except FileNotFoundError:
                pass
    return None


def write_json(path, row):
    with tempfile.NamedTemporaryFile(mode="w", dir=path.parent, delete=False) as out:
        json.dump(row, out, indent=2)
        out.write("\n")
        out.flush()
        os.fsync(out.fileno())
    os.replace(out.name, path)


def record_factor(root, p, q, path):
    if verified_factor(q, p) != q:
        raise ValueError("reported integer failed independent modular verification")
    record = {"exponent": p, "factor": str(q), "source": str(path.relative_to(root)), "pow_2_mod_factor": 1}
    if not (root / SECOND / "verified-factor.json").exists():
        write_json(root / SECOND / "verified-factor.json", record)
    print(f"verified proper divisor {q} from {record['source']}", flush=True)


def verify_product(path, p):
    data = path.read_bytes()
    e = 4 * p * math.lcm(*range(1, B1 + 1)) * 10007 * 10009 * 10037
    steps = e.bit_length() - 1
    if len(data) != 18 + (steps + 7) // 8 or struct.unpack("<BBII", data[:10]) != (3, 1, B1, steps):
        raise ValueError("stage-one exponent product header or size mismatch")
    payload = data[10:-8]
    reverse = int(bin(e)[3:][::-1], 2)
    checksum = sum(int.from_bytes(payload[i:i+8], "little") for i in range(0, len(payload), 8))
    if (int.from_bytes(payload, "little") != reverse or
            int.from_bytes(data[-8:], "little") != (checksum & ((1 << 64) - 1))):
        raise ValueError("stage-one exponent product or checksum mismatch")
    return steps


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def assignment(p, depth):
    return f"Pminus1=1,2,{p},-1,{B1},{B2},{depth}\n"


def header(path):
    try:
        with path.open("rb") as stream:
            data = stream.read(10)
    except FileNotFoundError:
        return None
    return struct.unpack("<BBQ", data) if len(data) == 10 else None


def terminal_stage_two(root, p, fft):
    stage = root / SECOND
    save = stage / f"p{p}.s2"
    tag = header(save)
    if tag is None:
        if save.exists():
            raise ValueError(f"incomplete stage-two header; preserving {save}")
        return False
    if tag[:2] != (3, 1):
        raise ValueError(f"unexpected stage-two file type {tag[:2]}; preserving {save}")
    encoded = tag[2]
    q = encoded & ((1 << 56) - 1)
    if q < B2:
        return False
    # Stock 21.0.2 jumps to its GCD after reading just the .s2 header when
    # q >= B2. The actual terminal product is still in the savefile.
    if tag != (3, 1, (RELOCATION << 56) | FINAL_Q):
        raise ValueError(f"unexpected near-terminal stage-two header {tag}; preserving {save}")
    log = (stage / f"p{p}.stat").read_text(errors="replace")
    output = subprocess.check_output([stage / "checkpoint-gcd", str(p), str(encoded),
                                      str(fft), save, "stage2"], text=True)
    low, divisor = output.split()
    report = rf"M{p} S2 at q = {q} \[100\.00% complete\][^\n]*Res64: {low}\."
    if not re.search(report, log.rsplit(PLAN, 1)[-1]) or PLAN not in log:
        raise ValueError("whole-band plan and terminal stage-two checkpoint fingerprint disagree")
    if divisor == "FULL":
        result = "inconclusive-full-gcd"
    elif divisor == "1":
        result = "NF"
    else:
        factor = verified_factor(divisor, p)
        if not factor:
            raise ValueError("terminal stage-two GCD is not a proper verified divisor")
        result = "F"
        record_factor(root, p, factor, save)
        print(f"Independent checkpoint GCD: Found {len(divisor)}-digit factor in Stage 2: {factor}", flush=True)
    receipt = {"exponent": p, "B1": B1, "B2": B2, "status": result, "gcd": divisor,
               "terminal_q": q, "relocation_prime": RELOCATION, "res64": low,
               "source": save.name, "sha256": digest(save), "method": "GMP gcd(saved S2 product, 2^p-1)"}
    path = stage / "verified-stage2-gcd.json"
    if path.exists() and json.loads(path.read_text()) != receipt:
        raise ValueError("existing recovery receipt differs from the checked terminal .s2")
    if not path.exists():
        write_json(path, receipt)
    print(f"independent whole-band terminal checkpoint GCD: {result}, q={q}", flush=True)
    return True


def prepare(root, p, fft, depth, source_row):
    source, stage = root / FIRST, root / SECOND
    first = f"p{p}"
    marker = stage / "predecessor.json"
    if marker.exists():
        receipt = json.loads(marker.read_text())
        if receipt["stage_one"] != source_row or receipt["assignment"] != assignment(p, depth).strip():
            raise ValueError("stage-two workspace belongs to a different predecessor or assignment")
        return True
    if any((stage / name).exists() for name in (first + ".s2", first + ".s1", f"q{p}")):
        raise ValueError("existing native restart lacks its stage-one handoff record")
    with tempfile.TemporaryDirectory(prefix=".handoff-", dir=stage) as tmp:
        tmp = Path(tmp)
        for name in (first + ".s1_prod", first + ".stat", "mlucas.cfg", "mlucas.ini"):
            subprocess.run(["/bin/cp", "-c", source / name, tmp / name], check=True)
        steps = verify_product(tmp / (first + ".s1_prod"), p)
        stat = (tmp / (first + ".stat")).read_text(errors="replace")
        if not any(row == source_row for row in rows(tmp / (first + ".stat"))):
            raise ValueError("stage-one result row and native log disagree")
        problem = None
        for name in (first + ".s1", first, f"q{p}"):
            archive = source / name
            if header(archive) != (3, 1, steps):
                continue
            # NF precedes the rename to .s1. A failure to rename or an
            # interruption here may leave just the completed primary or backup.
            print(f"independently checking stage-one {name} at terminal bit {steps}", flush=True)
            try:
                subprocess.run(["/bin/cp", "-c", archive, tmp / first], check=True)
                verify = subprocess.check_output([stage / "checkpoint-gcd", str(p), str(steps),
                                                  str(fft), tmp / first], text=True)
                low, divisor = verify.split()
                terminal = rf"M{p} S1 bit = {steps} \[100\.00% complete\][^\n]*Res64: {low}\.[^\n]*Residue shift count = 0\."
                if not re.search(terminal, stat):
                    raise ValueError("terminal stage-one log and binary checkpoint disagree")
                break
            except (ValueError, subprocess.CalledProcessError) as exc:
                problem = exc
                (tmp / first).unlink(missing_ok=True)
        else:
            if problem is not None:
                raise problem
            return False
        if divisor == "FULL":
            raise ValueError("stage-one terminal GCD is the full candidate")
        if int(divisor) != 1:
            record_factor(root, p, int(divisor), archive)
            return False
        (tmp / "worktodo.txt").write_text(assignment(p, depth))
        receipt = {"assignment": assignment(p, depth).strip(), "stage_one": source_row, "source_save": name,
                   "completed_bits": steps, "res64": low, "gcd": 1, "sha256": digest(tmp / first)}
        # A hard link creates each final name exactly once. An interrupted initial
        # copy can be verified and completed without replacing any native state.
        for path in tmp.iterdir():
            dest = stage / path.name
            try:
                os.link(path, dest)
            except FileExistsError:
                if digest(path) != digest(dest):
                    raise ValueError(f"pre-existing stage file differs from verified predecessor: {dest}")
        write_json(marker, receipt)
        return True


def normal_pressure():
    level = subprocess.check_output(["/usr/sbin/sysctl", "-n", "kern.memorystatus_vm_pressure_level"], text=True)
    return int(level) == 1


def supervise(root=ROOT, p=P, fft=20*1024*1024, depth=76, threads=2, poll=30, pressure=normal_pressure):
    stage = root / SECOND
    previous = None
    child = None
    with (stage / "gate.lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            return 0
        try:
            while True:
                found = find_factor(root, p)
                ended = child is not None and child.poll() is not None
                if found:
                    q, source = found
                    record_factor(root, p, q, source)
                    if child is not None and source.parent == stage:
                        child.wait()  # Let native result output and cleanup finish.
                    return 0
                if (stage / "predecessor.json").exists() and logged_nf(stage, p, fft, B2):
                    if child is not None:
                        child.wait()
                    print(f"native full-band NF at B2={B2}", flush=True)
                    return 0
                if ended:
                    print(f"native exit {child.returncode} before terminal evidence", flush=True)
                    return 1
                if child is None:
                    row = logged_nf(root / FIRST, p, fft, 0)
                    if not row:
                        state = "waiting for native stage-one no-factor result"
                    elif not pressure():
                        state = "waiting for normal macOS memory pressure"
                    elif prepare(root, p, fft, depth, row):
                        if find_factor(root, p) or not pressure():
                            continue
                        queue = (stage / "worktodo.txt").read_text()
                        if queue != assignment(p, depth):
                            raise ValueError("native production queue differs from the one authorized assignment")
                        if terminal_stage_two(root, p, fft):
                            return 0
                        unit = f"{fft//1024}K"
                        binary = root / "mlucas/Mlucas"
                        args = [binary, "-fft", unit, "-nthread", str(threads), "-shift", "0", "-pm1_s2_nbuf", "24"]
                        with (stage / "native.log").open("ab") as log:
                            child = subprocess.Popen(args, cwd=stage, stdout=log, stderr=subprocess.STDOUT,
                                                     pass_fds=(lock.fileno(),))
                        state = f"started native stage two PID {child.pid}, B1={B1}, B2={B2}, 24 table buffers"
                    else:
                        state = "waiting for exact terminal .s1, primary or secondary checkpoint"
                    if state != previous:
                        print(state, flush=True)
                        previous = state
                if child is not None:
                    try:
                        child.wait(timeout=poll)
                    except subprocess.TimeoutExpired:
                        pass
                else:
                    time.sleep(poll)
        finally:
            if child is not None and child.poll() is None:
                child.send_signal(signal.SIGINT)
                child.wait()


if __name__ == "__main__":
    def stop(signal_number, frame):
        raise SystemExit(0)

    signal.signal(signal.SIGTERM, stop)
    if hasattr(sys, "set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)
    sys.exit(supervise())
