"""Publish only the checkpoint written by the released client after its own check."""
import argparse
from datetime import datetime, timezone
import fcntl
import json
import os
from pathlib import Path
import re
import statistics
import struct
import subprocess
import sys
import tempfile

root = Path(__file__).resolve().parent
production = root.parent / "prp-332268407"
sys.path[:0] = [str(production), str(root.parent / "mfakto-78")]
from screened_prp_worker import checkpoint_step
from prmers_handoff import clone, digest, write_json

p = 332268407
block = 64
width = (p + 7) // 8
first_proof = (p + 127) // 128
native_bytes = 1342177320
name = f"m_{p}.ckpt"


def comparison_source(transfer):
    sources = ("ntt", "cuda", "stream")
    fields = transfer.keys() & {f"{kind}_{part}_sha256" for kind in sources for part in ("source", "report")}
    if not fields and "next_sha256" not in transfer:
        return None
    for source in sources:
        if fields == {f"{source}_source_sha256", f"{source}_report_sha256"}:
            return source
    raise ValueError("missing or mixed comparison provenance")


def check_stream_transfer(transfer, staged):
    report_path = root / "idle-stream/handoff.json"
    if (digest(report_path) != transfer["stream_report_sha256"]
            or digest(root / "scaled/idle-probe") != transfer["stream_source_sha256"]):
        raise ValueError("idle stream report or binary changed after staging")
    report = json.loads(report_path.read_bytes())
    if (report["exponent"] != p or report["anchor"] != transfer["last_native_verified"]
            or report["target"] != staged or report["runtime_seconds"] != transfer["segment_wall_seconds"]
            or report["predecessor_sha256"] != transfer["previous_native_sha256"]
            or report["source_sha256"] != transfer["stream_source_sha256"]):
        raise ValueError("idle stream receipt differs from the staged transfer")
    for key, label in (("x", "residue"), ("d", "product")):
        if report["hashes"][f"{key}-{staged+block}.bin"] != transfer["next_sha256"][label]:
            raise ValueError(f"idle stream {label} comparison changed after staging")


def read_transfer(source, staged):
    transfer = json.loads((source / "transfer.json").read_bytes())
    anchor = transfer["last_native_verified"]
    if (transfer["exponent"] != p or transfer["staged_live_step"] != staged
            or transfer["proof_power"] != 7 or transfer["first_required_proof_step"] != first_proof
            or not 0 < anchor < staged or anchor % block != p % block or (staged - anchor) % block
            or staged + block >= first_proof):
        raise ValueError("invalid checkpoint interval or proof settings")
    kind = comparison_source(transfer)
    if (kind == "stream") != ((anchor, staged) == (15479, 2589815)):
        raise ValueError("unexpected idle stream interval or missing stream metadata")
    if kind:
        if kind == "ntt" and (anchor, staged) != (8695, 9207):
            raise ValueError("unexpected T4 NTT interval")
        pair = transfer.get("next_sha256")
        if not isinstance(pair, dict) or set(pair) != {"residue", "product"}:
            raise ValueError(f"missing {kind.upper()} comparison registers")
        hashes = [*pair.values(), transfer[f"{kind}_source_sha256"], transfer[f"{kind}_report_sha256"],
                  transfer["previous_native_sha256"], transfer["staged_native_sha256"]]
        if any(not isinstance(h, str) or not re.fullmatch("[0-9a-f]{64}", h) for h in hashes):
            raise ValueError(f"invalid {kind.upper()} digest")
        if kind == "stream":
            check_stream_transfer(transfer, staged)
    return transfer


def compare_registers(checkpoint, target, transfer, directory):
    """Decode the released client's R4/R5, never its possibly later live registers."""
    kind = comparison_source(transfer)
    fingerprints = {}
    for role, prefix in (("residue", ""), ("product", "product-")):
        operation = "extract-prp-verified-product" if prefix else "extract-prp-verified"
        subprocess.run([root / "decode-pair", operation, str(p), checkpoint, directory], check=True)
        decoded = directory / f"prp-verified-{prefix}{target}.bin"
        if decoded.stat().st_size != width:
            raise ValueError(f"unexpected canonical {role} width")
        fingerprints[role] = digest(decoded)
        if kind:
            if fingerprints[role] != transfer["next_sha256"][role]:
                raise ValueError(f"released {role} differs from {kind.upper()} at step {target}")
        else:
            subprocess.run(["/usr/bin/cmp", decoded, root / f"segment-{prefix}{target}.bin"], check=True)
    return fingerprints


def checked_live(donor, log, transfer, target):
    staged = transfer["staged_live_step"]
    anchor = transfer["last_native_verified"]
    resume = f"Checkpoint at iteration {staged} is past the last verified iteration {anchor};"
    if (target != staged + block or resume not in log or "Resuming from a checkpoint." not in log
            or "Proof of power 7 " not in log or "Check FAILED!" in log
            or "proof generation disabled" in log or "missing or damaged" in log
            or f"[Gerbicz Li] Check passed! iter={target}" not in log.splitlines()):
        raise ValueError("released client has not checked this imported work")
    step = checkpoint_step(donor, p, target, native_bytes)
    if not step:
        raise ValueError("native checkpoint failed CRC and header validation")
    with donor.open("rb") as f:
        *_, good = struct.unpack("<IIIIIdII", f.read(36))
    if (good != target or step >= first_proof
            or f"Interrupted by user, state saved at iteration {step} " not in log):
        raise ValueError("verified step, proof boundary or saved iteration is inconsistent")
    return step


def run_details(transfer, target):
    kind = comparison_source(transfer)
    anchor, staged = transfer["last_native_verified"], transfer["staged_live_step"]
    details = {"verified_step_before_resume": anchor, "released_client_control": target,
               "segment_wall_seconds": transfer["segment_wall_seconds"]}
    if kind:
        return {**details, f"{kind}_live_step_handed_to_release": staged,
                f"{kind}_source_sha256": transfer[f"{kind}_source_sha256"],
                f"{kind}_report_sha256": transfer[f"{kind}_report_sha256"],
                f"{kind}_comparison_sha256": transfer["next_sha256"]}
    details["short_transform_live_step_handed_to_release"] = staged
    # Only the original pilot included a 128-step released-client control before staging.
    if (anchor, staged, target) != (4279, 4535, 4599):
        return details
    raw = {}
    for variant in ("stock", "balanced"):
        raw[variant] = [float(line.split()[-1]) for line in (root / f"{variant}.log").read_text().splitlines()
                        if line.startswith("TIMING ")]
    if any(len(s) != 7 for s in raw.values()):
        raise ValueError("incomplete square benchmark")
    med = {key: statistics.median(values) for key, values in raw.items()}
    return {**details, "verified_step_before_resume": 4151, "released_client_control": anchor,
            "square_ms_per_step_for_seven_groups_of_16": raw, "median_square_ms": med,
            "fraction_less_time_per_square": 1 - med["balanced"] / med["stock"],
            "cold_start_and_checks_in_timing": False}


def accept(staged, target):
    source = root / f"release-after-short-{staged}"
    donor, primary = source / name, production / name
    with (production / "worker.lock").open("a+") as lock, (source / "worker.lock").open("a+") as donor_lock:
        for handle in (lock, donor_lock):
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        transfer = read_transfer(source, staged)
        log = (root / f"released-after-short-{target}.log").read_text()
        live = checked_live(donor, log, transfer, target)
        details = run_details(transfer, target)
        with tempfile.TemporaryDirectory(dir=production) as td:
            tmp = Path(td)
            fingerprints = compare_registers(donor, target, transfer, tmp)
            new_sha = digest(donor)
            old_sha = digest(primary)
            if old_sha != new_sha:
                if old_sha != transfer["previous_native_sha256"]:
                    raise ValueError("another process advanced or changed the original production checkpoint")
                old = Path(str(primary) + ".old")
                if old.exists():
                    archive = root / f"prior-native-{digest(old)}.ckpt"
                    if not archive.exists():
                        os.link(old, archive)
                clone(primary, tmp / "last-native")
                clone(donor, tmp / "new-native")
                if digest(tmp / "new-native") != new_sha or digest(tmp / "last-native") != old_sha:
                    raise ValueError("cloned checkpoint differs from its source")
                os.replace(tmp / "last-native", old)
                os.replace(tmp / "new-native", primary)
        if checkpoint_step(primary, p, target, native_bytes) != live or digest(primary) != new_sha:
            raise ValueError("production readback failed")
        result = {"exponent": p, "utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                  "upstream_source_commit": "aa48ff32564597ce6b1f0e48a0b0dabf43c1835a",
                  "released_binary_sha256": digest(root.parent / "prmers-ll/prmers"),
                  "verified_step": target, "live_step": live, "full_bytes_per_register": width,
                  "canonical_verified_sha256": fingerprints, "production_checkpoint_sha256": new_sha,
                  "native_predecessor_sha256": transfer["previous_native_sha256"],
                  "proof_power": transfer["proof_power"], "first_required_proof_step": first_proof,
                  "primality": "undetermined", **details}
        write_json(production / f"accelerated-resume-{target}.json", result)
        print(f"Production restore accepted live={live} verified={target} sha256={new_sha}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("staged", type=int)
    parser.add_argument("target", type=int)
    args = parser.parse_args()
    accept(args.staged, args.target)
