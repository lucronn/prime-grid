"""Gate and supervise one stock GPU Lucas-Lehmer test on the local Mac."""
import argparse
import fcntl
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import plistlib
import re
import signal
import struct
import subprocess
import sys
import tempfile
import threading
import time
import zlib

P = 344700023
WIDTH = (P + 7) // 8
GPU_FFT_WORDS = 20971520
CPU_FFT_K = 20480
CPU_THREADS = 4
NAME = f"llunsafe_m_{P}.ckpt"
SIZE = 1342177312
RELEASE = "4.20.97-alpha-v100.51-aevum-v03111"
FALLBACK = [(12096, NAME, "d28fb0f8f0a959cafe66bb3f7d6012c6f3544480cb56be47b570d1aab61f99b8"),
            (10048, NAME + ".old", "a1afa9a2c27c684e19c6bd67a7d97d92606dfca7a290f952799bf30f5a5d45c2")]
RUNTIME = {"prmers": "c4a3315a45899d8548cd4e69c13328e124342c5bb012c6747a9636b934391e37",
           "kernels/prmers.cl": "2a04a13d3b5dbdee45a793b429fd90524cfda3983ba2c503ae62c21c20d50e48",
           "lib/libgmp.10.dylib": "f3bfad46ea7a791060e3f6f2e7f9a4d33cc4ea00c486496f62f885ca73c9060e",
           "lib/libgmpxx.4.dylib": "258b719a659aea6b729079e4f12809fb6c51ca4a4b92c7e329912cdb22e37340"}


def digest(path):
    with path.open("rb") as fp:
        return hashlib.file_digest(fp, "sha256").hexdigest()


def read_json(path):
    try:
        return json.loads(path.read_bytes())
    except (FileNotFoundError, ValueError):
        return None


def write_json(path, record):
    with tempfile.NamedTemporaryFile(dir=path.parent, mode="w", delete=False) as fp:
        json.dump(record, fp, indent=2)
        fp.write("\n")
        fp.flush()
        os.fsync(fp.fileno())
    os.replace(fp.name, path)


def clone(source, dest):
    # macOS copies through an APFS copy-on-write snapshot when supported.
    subprocess.run(["/bin/cp", "-c", source, dest], check=True)


def tool_module(path):
    spec = importlib.util.spec_from_file_location("factor_validation", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def factor_gate(root, high, common, exponent=P):
    complete = set()
    tf_pattern = re.compile(rb"M" + str(exponent).encode() + rb" has a factor:\s*(\d+)\b")
    tf = [(root / f"mfakto-{bit}", bit) for bit in range(77, high + 1)]
    pm = list(root.glob("pminus1-*"))
    for directory, bit in tf + [(d, None) for d in pm]:
        jsonfile = directory / ("results.json.txt" if bit else "results.txt")
        for record in common.rows(jsonfile):
            if record.get("exponent") != exponent:
                continue
            factors = record.get("factors", [])
            if isinstance(factors, list):
                for item in factors:
                    if (q := common.verified_factor(item, exponent)) is not None:
                        return "factor", str(q)
            if bit and common.complete_nf(record, exponent, bit - 1):
                complete.add(bit)
        pattern = tf_pattern if bit else common.PM_FACTOR
        names = (["production.log"] if bit == 77 else ["native.log"]) if bit else ["native.log", "background.log"]
        for name in names:
            try:
                with (directory / name).open("rb") as src:
                    for line in src:
                        match = pattern.search(line)
                        if line.endswith(b"\n") and match:
                            if (q := common.verified_factor(match[1], exponent)) is not None:
                                return "factor", str(q)
            except FileNotFoundError:
                pass
    for directory in pm + [root / "mfakto-chain"]:
        record = read_json(directory / "verified-factor.json")
        if isinstance(record, dict) and record.get("exponent") == exponent:
            if (q := common.verified_factor(record.get("factor"), exponent)) is not None:
                return "factor", str(q)
    missing = [n for n in range(77, high + 1) if n not in complete]
    return ("waiting", missing) if missing else ("ready", high)


def terminal_row(row, exponent=P):
    if not isinstance(row, dict) or row.get("exponent") != exponent or row.get("worktype") != "LL":
        return False
    status, res = row.get("status"), row.get("res64")
    if status not in ("P", "C") or not isinstance(res, str) or not re.fullmatch("[a-fA-F0-9]{16}", res):
        return False
    if status == "P" and int(res, 16) or row.get("shift-count") != 0 or row.get("errors") != {"gerbicz": 0}:
        return False
    try:
        program, osinfo, check = (row[k] for k in ("program", "os", "checksum"))
        if (program["name"], program["version"], osinfo["os"], osinfo["architecture"]) != ("prmers", RELEASE, "macOS", "arm64"):
            return False
        fft = row["fft-length"]
        if type(fft) != int or fft <= 0 or (exponent == P and fft != GPU_FFT_WORDS) or row.get("known-factors") or row.get("factors"):
            return False
        fields = [exponent, "LL", "", "", res.lower(), "", 0, fft, "gerbicz:0", "prmers", RELEASE,
                  "", "", "macOS", "arm64", row["timestamp"]]
        crc = zlib.crc32(";".join(str(x) for x in fields).encode())
        return check["version"] == 1 and check["checksum"] == f"{crc:08X}"
    except (KeyError, TypeError):
        return False


def native_step(path, validate=False):
    with path.open("rb") as src:
        if os.fstat(src.fileno()).st_size != SIZE:
            raise ValueError("wrong checkpoint length")
        header = src.read(28)
        version, exp, mode, backend, step, elapsed = struct.unpack("<IIIIId", header)
        if (version, exp, mode, backend) != (2, P, 2, 1) or step > P - 2 or not math.isfinite(elapsed) or elapsed < 0:
            raise ValueError("invalid native checkpoint header")
        if validate:
            crc, left = zlib.crc32(header), SIZE - 32
            while left:
                chunk = src.read(min(4 << 20, left))
                if not chunk:
                    raise ValueError("short checkpoint")
                crc = zlib.crc32(chunk, crc)
                left -= len(chunk)
            if struct.unpack("<I", src.read(4))[0] != ((~crc & 0xffffffff) ^ 0xa23777ac):
                raise ValueError("native CRC failure")
    return step


def gpu_files(run):
    candidates = []
    for name in (NAME, NAME + ".new", NAME + ".old"):
        path = run / name
        try:
            candidates.append((native_step(path), path))
        except (FileNotFoundError, ValueError, struct.error):
            pass
    return sorted(candidates, key=lambda pair: pair[0], reverse=True)


def recover(run, candidates, minimum):
    for step, path in candidates:
        if step < minimum:
            break
        try:
            native_step(path, validate=True)
        except (OSError, ValueError, struct.error):
            continue
        if path != run / NAME:
            with tempfile.TemporaryDirectory(dir=run) as td:
                temp = Path(td) / NAME
                clone(path, temp)
                os.replace(temp, run / NAME)
        return step
    raise RuntimeError("no valid native production save at or beyond the required iteration")


def cpu_header(path):
    try:
        with path.open("rb") as src:
            test, mod, step = struct.unpack("<BBQ", src.read(10))
            if (test, mod) == (1, 1) and step <= P - 2:
                return step
    except (FileNotFoundError, struct.error):
        pass
    return -1


class Handoff:
    def __init__(self, stage, high):
        self.stage, self.root = stage, stage.parent
        self.high = high
        self.common = tool_module(self.root / "mfakto-78" / "followup.py")
        self.backup = self.root / "prmers-ll"
        self.run = stage / "production"
        self.cpu = self.root / "mlucas"
        self.converter = stage / "mlucas_export_marin"
        self.child = None
        self.stopping = False
        self.wake = threading.Event()
        self.previous = None

    def gate(self):
        return factor_gate(self.root, self.high, self.common)

    def stop(self, *_):
        self.stopping = True
        self.wake.set()

    def cpu_sources(self, limit):
        candidates = [self.cpu / f"{x}{P}" for x in "pq"]
        candidates.extend(self.cpu.glob(f"p{P}.iter-*"))
        candidates.extend((self.root / "mlucas_export_archives").glob(f"p{P}.iter-*"))
        candidates.extend([self.run / "cpu-source.mlucas", self.run / "comparison.mlucas"])
        return sorted(((step, path) for path in candidates if 0 <= (step := cpu_header(path)) <= limit),
                      key=lambda pair: pair[0], reverse=True)

    def cpu_copy(self, dest, limit, minimum=0):
        # The native reader verifies all three residue hashes, the zero shift, size and error fields.
        stats = (self.cpu / f"p{P}.stat").read_text()
        with tempfile.TemporaryDirectory(dir=dest.parent) as td:
            scratch = Path(td)
            snap = scratch / "snapshot"
            for advertised, path in self.cpu_sources(limit):
                if advertised < minimum:
                    break
                try:
                    clone(path, snap)
                    if cpu_header(snap) != advertised:
                        continue
                    sha = digest(snap)
                    output = subprocess.check_output([sys.executable, "-B", self.stage / "prmers-target-import.py",
                                                      snap, scratch, sha], text=True, stderr=subprocess.DEVNULL)
                    record = json.loads(output)
                    pattern = rf"M{P} Iter# = {advertised} \[.*? Res64: {record['low64']}\..*?Residue shift count = 0\."
                    if not re.search(pattern, stats):
                        continue
                    os.replace(snap, dest)
                    return record
                except (OSError, ValueError, subprocess.CalledProcessError):
                    continue
        return None

    def initialize(self):
        if self.run.exists():
            seed = read_json(self.run / "seed.json")
            if not isinstance(seed, dict) or seed.get("exponent") != P:
                raise RuntimeError("production directory lacks its seed manifest")
            return seed
        with tempfile.TemporaryDirectory(dir=self.stage, prefix="prepare-") as tmp:
            scratch = Path(tmp)
            work = scratch / "production"
            work.mkdir()
            source = work / "cpu-source.mlucas"
            record = self.cpu_copy(source, P - 2)
            selected = None
            for step, basename, sha in FALLBACK:
                if record and record["step"] >= step:
                    break
                path = self.backup / basename
                if path.is_file() and digest(path) == sha and native_step(path, True) == step:
                    clone(path, work / NAME)
                    selected = {"exponent": P, "step": step, "source": basename, "native_sha256": sha}
                    break
            if selected is None:
                if not record:
                    raise RuntimeError("no validated CPU or GPU seed")
                output = subprocess.check_output([sys.executable, "-B", self.stage / "mlucas_export.py", source,
                                                  record["native_sha256"], self.converter, work], text=True)
                imported = json.loads(output)
                if any(imported[key] != record[key] for key in record):
                    raise RuntimeError("full CPU import record mismatch")
                selected = dict(record, exponent=P, source="cpu-source.mlucas")
            if native_step(work / NAME, validate=True) != selected["step"]:
                raise RuntimeError("published iteration differs from the selected seed")
            write_json(work / "seed.json", selected)
            os.rename(work, self.run)  # The state and manifest appear together.
            return selected

    def result(self):
        row = read_json(self.run / f"{P}_ll_result.json")
        if terminal_row(row, P) and any(row == r for r in self.common.rows(self.run / "results.txt")):
            return row
        return None

    def capture(self, seed):
        # The two saves may survive an interruption before a witness file is published.
        out = self.run / "witness"
        for step, path in gpu_files(self.run):
            if step <= seed["step"]:
                continue
            # Only completed renames are final. A stock .new can still be in flight.
            if path.name.endswith(".new"):
                continue
            subprocess.run([self.converter, "extract", str(P), path, out], check=True, stdout=subprocess.DEVNULL)
            witness = out / f"expected-{step}.bin"
            if witness.stat().st_size != WIDTH:
                raise RuntimeError("truncated witness")
            return witness
        return None

    def native_run(self, lockfd, start, interval, qualify):
        if (self.run / "worktodo.txt").exists():
            raise RuntimeError("unexpected assignment queue in explicit one-candidate directory")
        binary = self.backup / "prmers"
        for rel, sha in RUNTIME.items():
            if digest(self.backup / rel) != sha:
                raise RuntimeError("release file changed: " + rel)
        policy = ('(version 1)(allow default)(deny network*)(deny file-write*)'
                  '(allow file-write* (subpath ' + json.dumps(str(self.run)) + ')(literal "/dev/null")(literal "/dev/tty"))')
        if start < P - 2:
            # Stock retains its terminal save until both result writes succeed.
            # Delay the aggregate write until the complete residue has been archived.
            policy += '(deny file-write* (literal ' + json.dumps(str(self.run / "results.txt")) + '))'
        args = ["/usr/bin/sandbox-exec", "-p", policy, binary, str(P), "-llunsafe", "-engine-marin",
                "-d", "0", "-f", self.run, "-t", str(interval)]
        log = self.run / "native.log"
        with log.open("ab", buffering=0) as output, log.open("rb") as live:
            offset = output.tell()
            live.seek(offset)
            self.child = subprocess.Popen(args, cwd=self.run, stdout=output, stderr=subprocess.STDOUT,
                                          stdin=subprocess.DEVNULL, pass_fds=(lockfd,))
            print(f"started stock PrMers PID {self.child.pid}, step {start}, save interval {interval} s", flush=True)
            interrupted = False
            resumed = False
            startup = b""
            try:
                while self.child.poll() is None:
                    chunk = live.read()
                    if b"[Checkpoint] Warning: could not write checkpoint" in chunk:
                        raise RuntimeError("PrMers could not persist its checkpoint")
                    if not resumed:
                        startup += chunk
                        first = re.search(rb"\bIter: (\d+)\b", startup)
                        if first:
                            if b"Resuming from a checkpoint." not in startup or int(first[1]) != start:
                                raise RuntimeError("PrMers started from an unexpected iteration")
                            resumed = True
                            if not qualify and not self.stopping and self.gate()[0] == "ready":
                                # Defer the CPU stop until this steady-state process actually accepted the save.
                                self.retire_cpu()
                    if self.stopping or self.gate()[0] != "ready":
                        interrupted = True
                        break
                    if qualify and any(s > start and p.name == NAME for s, p in gpu_files(self.run)):
                        interrupted = True
                        break
                    time.sleep(2 if qualify else 30)
            finally:
                if self.child.poll() is None:
                    self.child.send_signal(signal.SIGINT)
                code = self.child.wait()
                self.child = None
            if self.result() or self.stopping or self.gate()[0] != "ready":
                return
            if start < P - 2 and any(s == P - 2 and p.name == NAME for s, p in gpu_files(self.run)):
                return
            if not interrupted or code not in (0, 1):
                raise RuntimeError(f"stock PrMers exited {code} before its expected checkpoint or result")
            with log.open("rb") as src:
                src.seek(offset)
                trace = src.read()
            if (b"Resuming from a checkpoint." not in trace or
                    not re.search(rb"\bIter: " + str(start).encode() + rb"\b", trace) or
                    b"Interrupted by user, state saved at iteration" not in trace):
                raise RuntimeError("stock client did not confirm the expected native resume and save")

    def verify(self, witness, seed):
        goal = int(witness.stem.split("-")[1])
        anchor = self.run / "comparison.mlucas"
        closest = (goal // 1000) * 1000
        deadline = time.monotonic() + 45 * 60
        while True:
            if self.stopping or self.gate()[0] != "ready":
                return None
            # Wait for the cheap short replay from the immediately preceding CPU save.
            current = max(cpu_header(self.cpu / f"{x}{P}") for x in "pq")
            if current >= closest or time.monotonic() >= deadline:
                break
            time.sleep(15)
        record = self.cpu_copy(anchor, goal)
        if not record:
            raise RuntimeError("no independently logged CPU anchor for the GPU witness")
        checklog = self.run / "comparison.log"
        args = [sys.executable, "-B", self.stage / "mlucas_export_compare.py", anchor, record["native_sha256"], witness]
        with checklog.open("wb") as out:
            verifier = subprocess.Popen(args, cwd=self.run, stdout=out, stderr=subprocess.STDOUT)
            try:
                while verifier.poll() is None:
                    if self.stopping or self.gate()[0] != "ready":
                        verifier.terminate()
                        return None
                    time.sleep(2)
                if verifier.returncode:
                    if b"full GMP residue disagrees" in checklog.read_bytes():
                        write_json(self.stage / "hold.json", {"reason": "independent CPU/GPU residue mismatch", "step": goal})
                    raise RuntimeError(f"CPU replay failed; details in {checklog}")
            finally:
                if verifier.poll() is None:
                    verifier.terminate()
                verifier.wait()
        comparison = read_json(checklog)
        if (not comparison or comparison["full_bytes_matched"] != WIDTH or comparison["cpu_start"] != record["step"]
                or comparison["gpu_step"] != goal or goal <= seed["step"] or comparison["canonical_sha256"] != digest(witness)):
            raise RuntimeError("unverified replay result")
        write_json(self.run / "matched.json", comparison)
        return comparison

    def cpu_queue_matches(self):
        try:
            return (self.cpu / "worktodo.txt").read_text().splitlines() == [f"Test={P}"]
        except FileNotFoundError:
            return False

    def retire_cpu(self):
        name = "local.eff-prime-search.mlucas"
        label = f"gui/{os.getuid()}/{name}"
        # A generic service label may have been reused for a different queue or executable.
        plist = Path.home() / "Library/LaunchAgents" / (name + ".plist")
        if not self.cpu_queue_matches() or not plist.is_file():
            return
        with plist.open("rb") as src:
            config = plistlib.load(src)
        if (config.get("Label") != name or config.get("ProgramArguments", [])[:1] != [str(self.cpu/"Mlucas")]
                or config.get("WorkingDirectory") != str(self.cpu)):
            return
        def identity():
            info = subprocess.run(["/bin/launchctl", "print", label], text=True, capture_output=True)
            if info.returncode == 113:
                return "unloaded", None
            if info.returncode != 0:
                raise RuntimeError("could not inspect CPU service")
            if (f"program = {self.cpu / 'Mlucas'}\n" not in info.stdout or
                    f"working directory = {self.cpu}\n" not in info.stdout):
                return "other", None
            pid = re.search(r"^\s*pid = (\d+)$", info.stdout, re.M)
            return "target", pid[1] if pid else None
        if identity()[0] == "other" or not self.cpu_queue_matches():
            return
        subprocess.run(["/bin/launchctl", "disable", label], check=True)
        state, pid = identity()
        if state == "target" and pid and self.cpu_queue_matches():
            sent = subprocess.run(["/bin/launchctl", "kill", "SIGINT", label], capture_output=True)
            if sent.returncode and identity() == ("target", pid) and self.cpu_queue_matches():
                raise RuntimeError("could not stop the candidate's CPU Lucas–Lehmer service")

    def finish_result(self, row, lockfd):
        import ll_terminal as terminal
        error = None
        try:
            evidence = terminal.read_evidence(self.run, P)
        except (OSError, ValueError, KeyError, TypeError) as exc:
            evidence, error = None, str(exc)
        record = {"exponent": P, "stock_ll_result": row, "disposition": terminal.disposition(row, evidence)}
        if error:
            record.update(disposition="conflicting_terminal_evidence", evidence_error=error)
        if evidence:
            record["full_terminal_bytes"] = evidence["residue"]["bytes"]
            record["canonical_sha256"] = evidence["residue"]["canonical_sha256"]
            first = evidence["first_stock_result"]
            record["first_stock_timestamp_utc"] = first["timestamp"] if first else row["timestamp"]
        write_json(self.stage / "terminal.json", record)
        if record["disposition"] != "composite":
            if record["disposition"] == "prime_report_pending_confirmation":
                print("A possible prime is ready for prompt private reporting to GIMPS. "
                      "The discovery files are in the production directory.", flush=True)
            print("Possible prime or conflicting terminal evidence. Starting independent Mlucas verification.", flush=True)
            check = terminal.confirm(self.stage, record, self.cpu / "Mlucas", self.cpu / "mlucas.cfg",
                                     CPU_FFT_K, CPU_THREADS, lockfd, lambda: self.stopping or self.gate()[0] == "factor",
                                     self.wake.wait)
            if check:
                print("Independent verification:", check["status"], flush=True)
            elif not self.stopping:
                state, q = self.gate()
                if state == "factor":
                    write_json(self.stage / "terminal.json", dict(record, factor=q,
                               disposition="verified_factor_conflicts_with_ll"))
                    self.retire_cpu()

    def run_locked(self, lockfd):
        while not self.stopping:
            saved = read_json(self.stage / "terminal.json")
            if isinstance(saved, dict) and saved.get("exponent") == P:
                if self.common.verified_factor(saved.get("factor"), P):
                    self.retire_cpu()
                    return
                if terminal_row(saved.get("stock_ll_result"), P):
                    if self.result() != saved["stock_ll_result"]:
                        raise ValueError("saved terminal summary conflicts with the two native result files")
                    self.finish_result(saved["stock_ll_result"], lockfd)
                    return
            state, detail = self.gate()
            if self.previous != (state, detail):
                print(f"{state}: {detail}", flush=True)
                self.previous = (state, detail)
            if state == "factor":
                write_json(self.stage / "terminal.json", {"exponent": P, "factor": detail})
                self.retire_cpu()
                return
            if result := self.result():
                self.finish_result(result, lockfd)
                return
            if state != "ready" or (self.stage / "hold.json").exists():
                # The CPU can still be running when a later P−1 result arrives.
                self.wake.wait(30)
                continue
            seed = self.initialize()
            if self.stopping or self.gate()[0] != "ready":
                continue
            matched = read_json(self.run / "matched.json")
            minimum = matched["gpu_step"] if matched else seed["step"]
            start = recover(self.run, gpu_files(self.run), minimum)
            if start == P - 2:
                import ll_terminal as terminal
                terminal.preserve(self.run, P, self.converter)
                self.native_run(lockfd, start, 45, qualify=True)
                continue
            if not matched:
                witness = self.capture(seed)
                if witness is None:
                    self.native_run(lockfd, start, 45, qualify=True)
                    continue
                matched = self.verify(witness, seed)
                if not matched:
                    continue
            if self.stopping or self.gate()[0] != "ready":
                continue
            self.native_run(lockfd, start, 4 * 3600, qualify=False)


def supervise(stage, high):
    worker = Handoff(stage, high)
    signal.signal(signal.SIGTERM, worker.stop)
    signal.signal(signal.SIGINT, worker.stop)
    with (stage / "handoff.lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            return 75  # A previous native child can still be committing its checkpoint.
        worker.run_locked(lock.fileno())
    # Unexpected removal or restart of the supervisor is retried by launchd.
    return 75 if worker.stopping else 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--through-bit", type=int, choices=range(77, 83), required=True)
    parser.add_argument("--status", action="store_true")
    args = parser.parse_args()
    root = Path(__file__).resolve().parent
    if args.status:
        w = Handoff(root, args.through_bit)
        print(json.dumps({"gate": w.gate(), "last_result": w.result(),
                          "seed": read_json(w.run / "seed.json"), "matched": read_json(w.run / "matched.json"),
                          "hold": read_json(root / "hold.json"), "terminal": read_json(root / "terminal.json"),
                          "confirmation": read_json(root / "independent-ll" / "confirmation.json")}))
    else:
        sys.exit(supervise(root, args.through_bit))
