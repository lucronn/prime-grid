"""Resume M344700023 from the Colab 24,000-step residue into an explicit state directory.

Copy this file, colab_ll_benchmark.py and colab_ll_continue.cu to the runtime.
Install gmpy2 if needed. For example:

  python colab_ll_continue.py --state /persistent/ll --seed M344700023-24000.le --until 34000
  python colab_ll_continue.py --state /persistent/ll --until 44000 --keep-residues 2

Use a filesystem supporting atomic directory rename and fsync. Each segment
writes 43,087,503 residue bytes. To move the chain to another runtime, retain
each step-*/receipt.json and the latest step's residue.le and native.log in
their same directories. Retaining its predecessor also supplies a backup.
With --keep-residues N, keep the newest N managed residue files plus any older
checkpoints published without that option. All receipts and native logs stay.
Pass the option on each invocation to continue pruning. Copy the state's
.residue-retention-id only when moving the same managed run to a new volume.
"""

import argparse
from collections import deque
import fcntl
import hashlib
import json
import os
from pathlib import Path
import shutil
import tempfile
import time
import uuid

import colab_ll_benchmark as bench


BASE = 24000
KNOWN = {
    BASE: "5eb8de23abd3d125539590e5a86c4808c3ef5d4f9ecb5aa67dd094c6cc0dbdb7",
    24001: "f439b42b722846f182ac324bfb39623883abb5f0cb5d2742c28c9cd7589779de",
    24002: "387a1b0a862dc8a1d036c70af137434f5dfb8546b1f9ac24fdb9a3f790902d99",
}
DRIVER = Path(__file__).with_name("colab_ll_continue.cu")
TOP = (1 << (bench.P % 8)) - 1


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def check_raw(raw, step, expected=None):
    if len(raw) != bench.WIDTH or raw[-1] > TOP:
        raise ValueError(f"Invalid M{bench.P} residue size or high bits at step {step}")
    if raw[-1] == TOP and raw.count(255) == bench.WIDTH - 1:
        raise ValueError(f"Residue equals the modulus at step {step}")
    sha = digest(raw)
    if (expected is not None and sha != expected) or (step in KNOWN and sha != KNOWN[step]):
        raise ValueError(f"Residue digest mismatch at step {step}")
    return sha


def advance_gmp(raw, count=1):
    import gmpy2 as g
    modulus = (g.mpz(1) << bench.P) - 1
    value = g.mpz.from_bytes(raw, "little")
    for _ in range(count):
        value = (g.square(value) - 2) % modulus
    return value.to_bytes(bench.WIDTH, "little")


def sync_dir(directory):
    fd = os.open(directory, os.O_RDONLY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def directory(state, step):
    return state / f"step-{step:09d}"


def publish(state, step, raw, parent, backend, log, retention=None):
    sha = check_raw(raw, step)
    receipt = {"format": 1, "exponent": bench.P, "step": step, "shift": 0,
               "bytes": bench.WIDTH, "little_sha256": sha, "canonical_sha256": digest(raw[::-1]),
               "parent_step": parent["step"] if parent else None,
               "parent_little_sha256": parent["little_sha256"] if parent else None,
               "backend": backend, "source_commit": bench.COMMIT,
               "log_sha256": digest(log.encode())}
    if retention is not None:
        receipt["retention_owner"] = retention.owner
    with tempfile.TemporaryDirectory(prefix=".staging-", dir=state) as scratch:
        stage = Path(scratch)
        for name, data in [("residue.le", raw), ("native.log", log.encode()),
                           ("receipt.json", (json.dumps(receipt, indent=2) + "\n").encode())]:
            with (stage / name).open("xb") as handle:
                handle.write(data)
                handle.flush()
                os.fsync(handle.fileno())
        sync_dir(stage)
        os.rename(stage, directory(state, step))
        sync_dir(state)
    return receipt


def read_checkpoint(state, item):
    folder = directory(state, item["step"])
    if json.loads((folder / "receipt.json").read_bytes()) != item:
        raise ValueError(f"On-disk receipt changed in {folder}")
    raw = (folder / "residue.le").read_bytes()
    check_raw(raw, item["step"], item["little_sha256"])
    if (digest(raw[::-1]) != item["canonical_sha256"] or
            digest((folder / "native.log").read_bytes()) != item["log_sha256"]):
        raise ValueError(f"Canonical digest or native log mismatch in {folder}")
    return raw


class ResidueRetention:
    def __init__(self, state, keep):
        if keep < 2:
            raise ValueError("Retain at least two residue files")
        self.state = state
        self.keep = keep
        self.present = deque()
        owner_file = state / ".residue-retention-id"
        if owner_file.exists():
            self.owner = owner_file.read_text().strip()
            if uuid.UUID(self.owner).hex != self.owner:
                raise ValueError("Invalid residue retention ID")
        else:
            self.owner = uuid.uuid4().hex
            with tempfile.TemporaryDirectory(prefix=".retention-", dir=state) as scratch:
                marker = Path(scratch) / "id"
                with marker.open("x") as handle:
                    handle.write(self.owner + "\n")
                    handle.flush()
                    os.fsync(handle.fileno())
                os.rename(marker, owner_file)
                sync_dir(state)

    def record(self, item):
        if item.get("retention_owner") != self.owner:
            return
        folder = directory(self.state, item["step"])
        payload = folder / "residue.le"
        if not folder.is_symlink() and not payload.is_symlink() and payload.is_file():
            self.present.append(item)

    def trim(self, verified_tip):
        if len(self.present) <= self.keep:
            return
        # The caller has reloaded the published tip. Verify the surviving backup
        # as well, including when recovering from a crash between publish and trim.
        for retained in (self.present[-1], self.present[-2]):
            if retained != verified_tip:
                read_checkpoint(self.state, retained)
        while len(self.present) > self.keep:
            old = self.present[0]
            folder = directory(self.state, old["step"])
            payload = folder / "residue.le"
            if folder.is_symlink() or payload.is_symlink():
                raise ValueError(f"Managed checkpoint path changed in {folder}")
            read_checkpoint(self.state, old)
            payload.unlink()
            sync_dir(folder)
            self.present.popleft()


def latest(state, seed, retention=None):
    generations = sorted(state.glob("step-*"))
    if not generations:
        if seed is None:
            raise ValueError("An empty state directory requires --seed M344700023-24000.le")
        raw = seed.read_bytes()
        item = publish(state, BASE, raw, None, "Colab/CUDALucas",
                       "Imported the SHA-256-pinned 24,000-step Colab checkpoint.\n", retention)
        if retention is not None:
            retention.record(item)
            raw = read_checkpoint(state, item)
        return item, raw
    previous = None
    for folder in generations:
        item = json.loads((folder / "receipt.json").read_bytes())
        step = item["step"]
        if (type(step) is not int or not BASE <= step <= bench.P - 2 or
                folder != directory(state, step) or
                (item["format"], item["exponent"], item["bytes"], item["shift"], item["source_commit"]) !=
                (1, bench.P, bench.WIDTH, 0, bench.COMMIT)):
            raise ValueError(f"Unexpected checkpoint metadata in {folder}")
        if previous is None:
            if (step, item["little_sha256"], item["parent_step"], item["parent_little_sha256"]) != (
                    BASE, KNOWN[BASE], None, None):
                raise ValueError("Missing or invalid 24,000-step anchor")
        elif (step <= previous["step"] or item["parent_step"] != previous["step"] or
              item["parent_little_sha256"] != previous["little_sha256"]):
            raise ValueError(f"Broken checkpoint parent at step {step}")
        if retention is not None:
            retention.record(item)
        previous = item
    raw = read_checkpoint(state, previous)
    return previous, raw


def compile_cuda(work, deadline):
    nvcc = shutil.which("nvcc") or "/usr/local/cuda/bin/nvcc"
    if not Path(nvcc).is_file():
        raise RuntimeError("CUDA backend needs an NVIDIA Linux GPU runtime with nvcc.")
    bench.source(work, driver=DRIVER.read_text(), with_resume=True)
    cmd = [nvcc, "-std=c++17", "-O2", "-arch=native", "benchmark.cu", "-lcufft", "-o", "resume"]
    code, log = bench.run_process(cmd, work, deadline)
    if code:
        raise RuntimeError(f"CUDA build exit {code}: {log[-4000:]}")
    return work / "resume"


def run_cuda(binary, work, raw, first, stop, reference, deadline):
    # Each child receives a private, already-validated residue, and can only
    # publish after the first update after reload agrees with GMP in full.
    with tempfile.TemporaryDirectory(dir=work) as scratch:
        scratch = Path(scratch)
        input_file = scratch / "input.le"
        input_file.write_bytes(raw)
        code, log = bench.run_process([str(binary), str(first), str(stop), str(input_file)], scratch, deadline)
        if code:
            raise RuntimeError(f"CUDA segment {first}..{stop} exited {code}: {log[-4000:]}")
        if (scratch / "first.le").read_bytes() != reference:
            raise ArithmeticError(f"CUDA reload disagrees with GMP at step {first + 1}")
        log += f"\nFull step {first + 1} matched GMP. Little-endian SHA-256 {digest(reference)}\n"
        return (scratch / "last.le").read_bytes(), log


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--state", type=Path, required=True)
    parser.add_argument("--seed", type=Path)
    parser.add_argument("--until", type=int, required=True, help="absolute last iteration for this invocation")
    parser.add_argument("--segment-steps", type=int, default=24000)
    parser.add_argument("--timeout", type=int, default=600, help="CUDA wall budget in seconds per invocation")
    parser.add_argument("--backend", choices=("cuda", "gmp"), default="cuda")
    parser.add_argument("--keep-residues", type=int, metavar="N",
                        help="keep the newest N residue files published with retention in this run (minimum 2)")
    args = parser.parse_args()
    if not BASE <= args.until <= bench.P - 2 or min(args.segment_steps, args.timeout) < 1:
        parser.error("Invalid target step, segment size, or timeout.")
    if args.keep_residues is not None and args.keep_residues < 2:
        parser.error("--keep-residues requires N >= 2")
    state = args.state.resolve()
    state.mkdir(parents=True, exist_ok=True)
    with (state / ".writer.lock").open("a+b") as lock, tempfile.TemporaryDirectory() as tmp:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        retention = ResidueRetention(state, args.keep_residues) if args.keep_residues is not None else None
        parent, raw = latest(state, args.seed, retention)
        if retention is not None:
            retention.trim(parent)
        print(f"Validated step {parent['step']}, {parent['little_sha256']}", flush=True)
        if parent["step"] >= args.until:
            return
        work = Path(tmp)
        deadline = time.monotonic() + args.timeout
        binary = compile_cuda(work, deadline) if args.backend == "cuda" else None
        while parent["step"] < args.until:
            first = parent["step"]
            if binary and time.monotonic() >= deadline:
                raise TimeoutError(f"CUDA time budget reached after published step {first}")
            stop = min(args.until, first + args.segment_steps)
            reference = advance_gmp(raw)
            check_raw(reference, first + 1)
            if binary:
                raw, log = run_cuda(binary, work, raw, first, stop, reference, deadline)
                backend = "CUDALucas/CUDA"
            else:
                raw = advance_gmp(reference, stop - first - 1) if stop > first + 1 else reference
                log = f"GMP ordinary modular remainder, {first}..{stop}, unshifted.\n"
                backend = "GMP"
            parent = publish(state, stop, raw, parent, backend, log, retention)
            if retention is not None:
                raw = read_checkpoint(state, parent)
                retention.record(parent)
                retention.trim(parent)
            print(f"Published step {stop}, {parent['little_sha256']}", flush=True)
        if parent["step"] == bench.P - 2:
            print("Final Lucas–Lehmer residue is", "nonzero" if any(raw) else "zero")


if __name__ == "__main__":
    main()
