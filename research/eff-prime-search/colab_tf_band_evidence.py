"""Validate and retain consecutive stock mfaktc batches for M344700023."""

import base64
import hashlib
import json
import math
import os
import re
import tempfile
import zlib
from dataclasses import dataclass
from pathlib import Path

import colab_tf_benchmark as tf


ROOT = Path.home() / "Library/Application Support/eff-prime-search"
SEED_DIR = ROOT / "colab-a100-dec09"
BAND_DIR = ROOT / "colab-tf-band-80-81"
SEED_SHA = "f1baf416b1d8f4563cf1355f099d4769acf3ef1588b9a0e8b12381322bc354dc"
GPU = "NVIDIA A100-SXM4-40GB"
KERNEL = "barrett87_mul32_gs"
FILES = {"native.log", "receipt.json", tf.CHECKPOINT, "results.json.txt"}


def require(test, message):
    if not test:
        raise ValueError(message)


@dataclass(frozen=True)
class Progress:
    count: int = 0
    checkpoint: str | None = None
    factors: tuple = ()

    @property
    def terminal(self):
        return bool(self.factors) or self.count == len(tf.CLASSES)


def verify_divisor(value, exponent=tf.P):
    text = str(value)
    require(re.fullmatch(r"[1-9]\d{0,29}", text), "invalid reported divisor")
    q = int(text)
    require(q > 1 and q.bit_length() < exponent and pow(2, exponent, q) == 1,
            "reported divisor fails independent modular check")
    return q


def check_result(raw, full, kernel, details, *, exponent=tf.P, lo=tf.LO, hi=tf.HI):
    lines = raw.decode("ascii").splitlines()
    require(len(lines) == 1, "expected exactly one stock result")
    row = json.loads(lines[0])
    require((row["exponent"], row["worktype"], row["bitlo"], row["bithi"]) ==
            (exponent, "TF", lo, hi) and row["rangecomplete"] is full, "wrong result range")
    require(row["program"] == {"name": "mfaktc", "version": "0.24.1", "kernel": kernel,
                               "details": details} and
            row["os"] == {"os": "Linux", "architecture": "x86_64"}, "wrong stock result metadata")
    require(re.fullmatch(r"\d{4}-\d\d-\d\d \d\d:\d\d:\d\d", row["timestamp"]),
            "invalid result timestamp")
    values = row.get("factors", [])
    require(isinstance(values, list) and all(isinstance(v, str) for v in values), "invalid factor list")
    factors = [verify_divisor(v, exponent) for v in values]
    require(all(1 << lo <= q < 1 << hi for q in factors) and factors == sorted(set(factors)),
            "factor outside stock range or repeated")
    require(row["status"] == ("F" if factors else "NF") and (full or factors), "invalid stock disposition")
    fields = [str(exponent), "TF", ",".join(values), "", str(lo), str(hi), str(int(full)),
              "", "", "mfaktc", "0.24.1", kernel, details, "Linux", "x86_64", row["timestamp"]]
    crc = zlib.crc32(";".join(fields).encode())
    require(row["checksum"] == {"version": 1, "checksum": f"{crc:08X}"}, "stock result CRC mismatch")
    return factors


def validate(prior, files):
    require(not prior.terminal and {"receipt.json", "native.log"} <= files.keys() <= FILES,
            "unexpected batch contents or prior terminal result")
    receipt = json.loads(files["receipt.json"])
    log = files["native.log"].decode("ascii")
    require("mfaktc v0.24.1 (64-bit build)" in log and
            re.search(r"number of tests\s+104\s+successful tests\s+104\s+self-test PASSED!", log)
            and re.search(r"(?m)^\s*name\s+" + re.escape(GPU) + "$", log)
            and re.search(r"(?m)^\s*compute capability\s+8\.0$", log), "stock hardware or self-test mismatch")
    start = f"Starting trial factoring M{tf.P} from 2^{tf.LO} to 2^{tf.HI}"
    require(log.count(start) == 1 and log.index("self-test PASSED!") < log.index(start), "wrong native assignment")
    target = log.split(start)[1]
    require(f'Using GPU kernel "{KERNEL}"' in target, "wrong native trial-factoring kernel")
    prev_ms = 0
    if prior.checkpoint is not None:
        n, prev_ms, old_factors = tf.parse_checkpoint(prior.checkpoint)
        require(n == prior.count and not old_factors and "found a valid checkpoint file!" in target
                and re.search(rf"last finished class was:\s*{tf.CLASSES[n-1]}\b", target)
                and re.search(rf"previous work took {prev_ms} ms\b", target), "native resume point mismatch")
    rows = re.findall(r"(?m)^CLASS\s+(\d+)\s+(\d+)\s+(\d+(?:\.\d+)?)\s+[\d.]+\s*$", target)
    require(len(rows) > 0 and len(rows) == len(re.findall(r"(?m)^CLASS\b", target)), "missing or malformed class row")
    last = prior.count + len(rows)
    ids = [int(x) for x, _, _ in rows]
    require(last <= len(tf.CLASSES) and ids == tf.CLASSES[prior.count:last] and
            [int(i) for _, i, _ in rows] == list(range(prior.count + 1, last + 1)), "noncontiguous native classes")
    native_time = sum(float(t) for _, _, t in rows)
    require(all(float(t) > 0 for _, _, t in rows), "invalid class timing")
    entries = sum((tf.HIGH_K-c)//tf.MOD - (tf.LOW_K-1-c)//tf.MOD for c in ids)
    release = tf.ASSETS["12.0.1"]
    expected = {"exponent": tf.P, "band": [tf.LO, tf.HI], "mfaktc": "0.24.1", "gpu": GPU,
                "compute_capability": "8.0", "kernel": KERNEL, "asset_sha256": release,
                "k_inclusive": [tf.LOW_K, tf.HIGH_K], "k_modulus": tf.MOD, "total_admissible_classes": 960,
                "new_classes": ids, "total_completed_classes": last, "new_in_band_class_entries": entries,
                "stock_known_factor_tests": 104, "native_exit": 0}
    require(all(receipt.get(k) == v for k, v in expected.items()) and
            re.fullmatch(r"\d+(?:\.\d+)+", receipt["driver"]), "receipt differs from stock run")
    require(math.isfinite(receipt["wall_seconds"]) and receipt["wall_seconds"] + .05 >= native_time,
            "impossible wall time")
    factors = sorted({verify_divisor(q, tf.P) for q in re.findall(rf"M{tf.P} has a factor:\s*(\d+)", target)})
    require(all((q-1) % (2*tf.P) == 0 and (q-1)//(2*tf.P) % tf.MOD in ids for q in factors),
            "reported factor outside the processed classes")
    end = None
    if tf.CHECKPOINT in files:
        end = files[tf.CHECKPOINT].decode("ascii")
        n, elapsed, saved = tf.parse_checkpoint(end)
        require(n == last and end == receipt["checkpoint"] and sorted(saved) == factors,
                "checkpoint differs from logged progress")
        delta = (elapsed-prev_ms)/1000
        # The native timers are sampled separately. Times >= 100 s are printed with fewer decimals.
        rounding = sum(.001 + .5 * 10 ** -len(t.partition(".")[2]) for _, _, t in rows)
        require(abs(delta-native_time) <= rounding and receipt["native_seconds"] == delta,
                "native timing differs from checkpoint")
    else:
        require(receipt["checkpoint"] is None and receipt["native_seconds"] is None, "missing claimed checkpoint")
    if "results.json.txt" in files:
        # mfaktc writes the compiled CUDA toolkit and device architecture in its result.
        require(re.search(r"(?m)^\s*binary compiled for CUDA\s+12\.0$", log), "unexpected toolkit")
        stock = check_result(files["results.json.txt"], last == 960, KERNEL, "CUDA 12.0 arch 8.0",
                             exponent=tf.P, lo=tf.LO, hi=tf.HI)
        require(stock == factors, "factor reports disagree")
    else:
        require(last < 960 and end is not None and not factors, "missing terminal stock result")
    require(receipt["verified_factors"] == factors, "receipt's factors differ from native report")
    return Progress(last, end, tuple(factors))


def seed(seed_dir=SEED_DIR):
    cp = (seed_dir / tf.CHECKPOINT).read_bytes()
    require(hashlib.sha256(cp).hexdigest() == SEED_SHA, "original checkpoint digest differs")
    stamp = "20261209T050318333773Z"
    files = {tf.CHECKPOINT: cp, "native.log": (seed_dir / f"native-{stamp}.log").read_bytes(),
             "receipt.json": (seed_dir / f"receipt-{stamp}.json").read_bytes()}
    return validate(Progress(), files)


def replay(root, initial):
    progress = initial
    for folder in sorted(root.glob("batch-*")):
        require(folder.is_dir() and folder.name == f"batch-{progress.count+1:04d}", "gap in saved batch history")
        progress = validate(progress, {f.name: f.read_bytes() for f in folder.iterdir()})
    return progress


def commit(root, previous, files):
    progress = validate(previous, files)
    final = root / f"batch-{previous.count+1:04d}"
    require(not final.exists(), "batch already exists")
    with tempfile.TemporaryDirectory(dir=root, prefix=".batch-") as staging:
        holder = Path(staging) / "validated"
        holder.mkdir()
        for name, raw in files.items():
            tf.atomic(holder / name, raw)
        for directory in (holder, root):
            if directory == root:
                os.rename(holder, final)
            fd = os.open(directory, os.O_RDONLY)
            try:
                os.fsync(fd)
            finally:
                os.close(fd)
    return progress


def decode_batch(output):
    records = [json.loads(line.removeprefix("TF_BATCH ")) for line in output.splitlines()
               if line.startswith("TF_BATCH ")]
    require(len(records) == 1 and set(records[0]) <= FILES, "missing or unexpected saved batch")
    return {name: base64.b64decode(data, validate=True) for name, data in records[0].items()}
