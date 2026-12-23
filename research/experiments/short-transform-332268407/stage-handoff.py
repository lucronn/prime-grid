"""Put two computed live registers into a private copy of a stock checkpoint."""
import argparse
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import struct
import subprocess
import sys
import tempfile
import zlib

root = Path(__file__).resolve().parent
p, block, power = 332268407, 64, 7
reg_size = 20971520 * 8
name = f"m_{p}.ckpt"

def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def points():
    spans, span = [0], (p + 1) // 2
    for _ in range(power):
        spans += [x + span for x in spans]
        span = (span + 1) // 2
    return sorted([p, *spans[1:]])

def copy_exact(src, dst, count):
    while count:
        data = src.read(min(2**20, count))
        if not data:
            raise ValueError("truncated register")
        dst.write(data)
        count -= len(data)

def cuda_segment(anchor, end, good):
    """Validate the complete CUDA history before importing either register."""
    sys.path.insert(0, str(Path.home() / "Projects/eff-prime-search"))
    import colab_prp
    folder = root.parent / f"colab-prp-{p}"
    report_path = folder / "verified-transfer.json"
    report = json.loads(report_path.read_bytes())
    config = colab_prp.inputs()
    colab_prp.validate(report, config)
    if (report["target"] != end or report["seed"] != 3 or report["exponent"] != p
            or report["predecessor_verified"] != good or good != colab_prp.ANCHOR
            or report["predecessor_sha256"] != digest(anchor)):
        raise ValueError("CUDA reference and native checkpoint disagree")
    comparisons = {}
    for key, prefix, label in (("x", "", "residue"), ("d", "product-", "product")):
        payload = folder / f"segment-{prefix}{end}.bin"
        if payload.stat().st_size != (p + 7) // 8 or digest(payload) != report["hashes"][f"{key}-{end}.bin"]:
            raise ValueError("CUDA endpoint failed transfer check")
        comparisons[label] = report["hashes"][f"{key}-{end+block}.bin"]
    times = {step: seconds for step, error, seconds in report["checks"]}
    metadata = {"next_sha256": comparisons, "cuda_source_sha256": report["source_sha256"],
                "cuda_report_sha256": digest(report_path)}
    runtime = times[end] if report.get("restored_step") == good else times[end] - times[good]
    return folder, runtime, metadata


def check_segment_log(path, start, stop):
    passes = [line for line in path.read_text().splitlines() if not line.startswith("[GPU memory ")]
    if passes != ["PASS restored residue", "PASS restored Gerbicz product",
                  "PASS cumulative base-3 Gerbicz identity", f"PASS checked segment {start}..{stop}"]:
        raise ValueError(f"incomplete or unexpected segment log for {start}..{stop}")


def ntt_segment(anchor, end, good):
    """Verify the T4 upload, Mac controls, exact NTT checks and two returned registers."""
    if (good, end) != (8695, 9207):
        raise ValueError("unexpected T4 NTT interval")
    folder = root.parent / f"colab-prp-{p}"
    raw = (folder / "ntt-final.json").read_bytes()
    report_sha = hashlib.sha256(raw).hexdigest()
    if report_sha != "3e34c56b80f1dd14f3a526d9ff33ddd00c5b9fc52e54ed4872fffcaad567777e":
        raise ValueError("T4 NTT report changed")
    report = json.loads(raw)
    if (report["anchor"] != good or report["target"] != end
            or digest(folder / "ntt-input.tar.gz") != report["source_sha256"]):
        raise ValueError("T4 NTT source or interval differs from the report")

    sys.path.insert(0, str(Path.home() / "Projects/eff-prime-search"))
    import colab_prp
    config = colab_prp.inputs()
    if (config["exponent"] != p or colab_prp.ANCHOR != good
            or digest(anchor) != colab_prp.CHECKPOINT):
        raise ValueError("T4 NTT predecessor differs from the verified native checkpoint")
    refs = config["references"]
    prefix = json.loads((root.parent / f"prp-{p}" / "independent-prefix.json").read_bytes())
    if (prefix["exponent"] != p or prefix["seed"] != 3 or prefix["verified_step"] != 55
            or refs["x-55.bin"] != prefix["canonical_sha256"]["verified"]
            or report["cuFFT"]["x-55.bin"] != refs["x-55.bin"]):
        raise ValueError("T4 cuFFT seed replay differs from GMP at step 55")
    for step in (4279, 4599, good):
        for key in ("x", "d"):
            filename = f"{key}-{step}.bin"
            if not report["hashes"][filename] == report["cuFFT"][filename] == refs[filename]:
                raise ValueError(f"T4 NTT, cuFFT and Mac disagree on {filename}")

    for start, stop in ((4279, 4599), (good, end), (end, end + block)):
        check_segment_log(folder / f"ntt-run-{start}.log", start, stop)
    comparisons = {}
    for key, role, label in (("x", "", "residue"), ("d", "product-", "product")):
        payload = root / f"segment-{role}{end}.bin"
        if payload.stat().st_size != (p + 7) // 8 or digest(payload) != report["hashes"][f"{key}-{end}.bin"]:
            raise ValueError(f"T4 NTT {label} failed transfer check")
        comparisons[label] = report["hashes"][f"{key}-{end+block}.bin"]
    started, finished = report["log_times"][str(good)]
    metadata = {"next_sha256": comparisons, "ntt_source_sha256": report["source_sha256"],
                "ntt_report_sha256": report_sha}
    return root, finished - started, metadata


def stream_segment(anchor, end, good):
    """Bind the verified native save to the entire stream and its final comparison."""
    if (good, end) != (15479, 2589815):
        raise ValueError("unexpected idle stream interval")
    sys.path.insert(0, str(root))
    from idle_search import load_head
    head = load_head()
    folder = root / "idle-stream"
    raw = (folder / "handoff.json").read_bytes()
    report = json.loads(raw)
    receipt_path = root.parent / f"prp-{p}" / f"accelerated-resume-{good}.json"
    receipt = json.loads(receipt_path.read_bytes())
    predecessor = receipt["production_checkpoint_sha256"]
    if (receipt["exponent"] != p or receipt["verified_step"] != good or receipt["proof_power"] != power
            or predecessor != digest(anchor) or predecessor != report["predecessor_sha256"]
            or predecessor != head["predecessor_sha256"]):
        raise ValueError("idle stream and native receipt disagree")
    runtime = report["runtime_seconds"]
    if (report["exponent"] != p or report["anchor"] != good or report["target"] != end
            or head["step"] != end or report["source_sha256"] != head["source_sha256"]
            or report["source_sha256"] != digest(root / "scaled/idle-probe")
            or not math.isfinite(runtime) or runtime <= 0 or runtime != head["runtime_seconds"]):
        raise ValueError("idle stream history, endpoint or binary changed")
    check_segment_log(folder / "comparison.log", end, end + block)
    fingerprints = {}
    comparisons = {}
    for key, prefix, label in (("x", "", "residue"), ("d", "product-", "product")):
        for step in (end, end + block):
            payload = folder / f"segment-{prefix}{step}.bin"
            if payload.stat().st_size != (p + 7) // 8:
                raise ValueError(f"wrong idle stream {label} length at {step}")
            fingerprints[f"{key}-{step}.bin"] = digest(payload)
        if head["hashes"][key] != fingerprints[f"{key}-{end}.bin"]:
            raise ValueError(f"idle stream {label} differs from its checked history")
        comparisons[label] = fingerprints[f"{key}-{end+block}.bin"]
    if fingerprints != report["hashes"]:
        raise ValueError("idle stream register transfer failed")
    metadata = {"next_sha256": comparisons, "stream_source_sha256": report["source_sha256"],
                "stream_report_sha256": hashlib.sha256(raw).hexdigest()}
    return folder, runtime, metadata


def stage(anchor, end, cuda=False, ntt=False, stream=False):
    with anchor.open("rb") as inp:
        v, exponent, mode, backend, live, elapsed, B, good = struct.unpack("<IIIIIdII", inp.read(36))
    if ((v, exponent, mode, backend, B) != (4, p, 1, 1, block) or not (good <= live < end < p)
            or not math.isfinite(elapsed) or elapsed < 0 or good % B != p % B or (end - good) % B):
        raise ValueError("incompatible checkpoint header or segment")
    if anchor.stat().st_size != 36 + 8 * reg_size + 4:
        raise ValueError("unexpected native checkpoint length")
    # This pilot stages no proof residue files. Refuse a range that needs one.
    if end + B >= points()[0]:
        raise ValueError("this pilot stage does not import proof residue files")
    if stream:
        payload_dir, runtime, metadata = stream_segment(anchor, end, good)
    elif ntt:
        payload_dir, runtime, metadata = ntt_segment(anchor, end, good)
    elif cuda:
        payload_dir, runtime, metadata = cuda_segment(anchor, end, good)
    else:
        log = root / f"segment-{end}.log"
        if f"PASS checked segment {good}..{end}\n" not in log.read_text():
            raise ValueError("no successful check for this interval")
        payload_dir, runtime, metadata = root, log.stat().st_mtime - log.stat().st_birthtime, {}
    target = root / f"release-after-short-{end}"
    if target.exists() and any(target.iterdir()):
        raise FileExistsError(f"an earlier attempt exists at {target}")
    decode = root / "decode-pair"
    for kind in ("extract-prp-verified", "extract-prp-verified-product"):
        subprocess.run([decode, kind, str(p), anchor, root], check=True)
    with tempfile.TemporaryDirectory(dir=root) as td:
        tmp = Path(td)
        publish = tmp / "publish"
        publish.mkdir()
        out = publish / name
        subprocess.run(["/bin/cp", "-c", anchor, out], check=True)
        with out.open("r+b") as f:
            # Keep goodIter, R4 and R5 from the released client's trusted anchor.
            # The released client therefore treats the new head as unverified.
            f.seek(16)
            f.write(struct.pack("<Id", end, elapsed + max(runtime, 0)))
            for index, role in enumerate(("", "product-")):
                payload = payload_dir / f"segment-{role}{end}.bin"
                scratch = tmp / f"encoded-{index}"
                subprocess.run([decode, "create", str(p), str(end), payload, scratch], check=True)
                # The existing encoder independently verifies the digits, weights and CRC.
                with (scratch / f"llunsafe_m_{p}.ckpt").open("rb") as words:
                    words.seek(28)
                    f.seek(36 + index * reg_size)
                    copy_exact(words, f, reg_size)
            f.seek(0)
            remain = 36 + 8 * reg_size
            crc = 0
            while remain:
                data = f.read(min(remain, 4 << 20))
                if not data:
                    raise ValueError("short native checkpoint")
                crc = zlib.crc32(data, crc)
                remain -= len(data)
            f.write(struct.pack("<I", (~crc & 0xffffffff) ^ 0xa23777ac))
            f.flush()
            os.fsync(f.fileno())
        readback = tmp / "readback"
        for kind, role in (("extract-prp", ""), ("extract-prp-live-product", "product-")):
            subprocess.run([decode, kind, str(p), out, readback], check=True)
            subprocess.run(["/usr/bin/cmp", payload_dir / f"segment-{role}{end}.bin",
                            readback / f"prp-live-{role}{end}.bin"], check=True)
        manifest = {"exponent": p, "previous_native_sha256": digest(anchor),
                    "last_native_verified": good, "staged_live_step": end,
                    "staged_native_sha256": digest(out), "proof_power": power,
                    "first_required_proof_step": points()[0], "segment_wall_seconds": runtime, **metadata}
        with (publish / "transfer.json").open("x") as transfer:
            json.dump(manifest, transfer, indent=2, allow_nan=False)
            transfer.write("\n")
            transfer.flush()
            os.fsync(transfer.fileno())
        # Make the live register pair and its receipt visible in the same rename.
        publish.rename(target)
    print("Staged previously verified anchor and new live registers:", target, flush=True)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("anchor", type=Path)
    parser.add_argument("end", type=int)
    method = parser.add_mutually_exclusive_group()
    method.add_argument("--cuda", action="store_true")
    method.add_argument("--ntt", action="store_true")
    method.add_argument("--stream", action="store_true")
    args = parser.parse_args()
    with (args.anchor.resolve().parent / "worker.lock").open("a+") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        stage(args.anchor.resolve(), args.end, args.cuda, args.ntt, args.stream)
