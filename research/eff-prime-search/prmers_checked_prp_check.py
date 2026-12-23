"""Read both stock Gerbicz PRP registers and compare them with GMP squaring from seed 3."""
import argparse
from datetime import datetime, timezone
import hashlib
import math
import os
from pathlib import Path
import re
import struct
import subprocess
import tempfile
import time

import gmpy2 as g

import prmers_handoff as h


def advance(p, modulus, value, count):
    for _ in range(count):
        square = value * value
        value = (square & modulus) + (square >> p)
        if value >= modulus:
            value -= modulus
        if value != square % modulus:
            raise ArithmeticError("GMP Mersenne folding and division disagree")
    return value


def check(stage, decoder, p, first_verified, after=None):
    native = stage / f"m_{p}.ckpt"
    modulus = (g.mpz(1) << p) - 1
    start = time.monotonic()
    if after is None:
        value = advance(p, modulus, g.mpz(3), first_verified)
    deadline = time.monotonic() + 240
    while not native.exists() and time.monotonic() < deadline:
        time.sleep(1)
    with tempfile.TemporaryDirectory(dir=stage) as tmp:
        scratch = Path(tmp)
        pinned = scratch / "native.ckpt"
        os.link(native, pinned)
        with pinned.open("rb") as fp:
            version, exp, mode, backend, live, elapsed, block, good = struct.unpack("<IIIIIdII", fp.read(36))
        if ((version, exp, mode, backend) != (4, p, 1, 1) or not math.isfinite(elapsed)
                or elapsed < 0 or not first_verified <= good <= live <= p):
            raise ValueError("unexpected stock verified PRP checkpoint")
        if after is not None:
            previous = h.read_json(after)
            prior_native = stage / f"m_{p}.ckpt.old"
            if (not previous or previous.get("exponent") != p or previous.get("original_seed") != 3 or
                    not previous.get("two_gmp_reductions_agree") or previous.get("native_sha256") != h.digest(prior_native)):
                raise ValueError("previous native save does not match its independent audit")
            first_verified = previous["stored_verified_step"]
            if good < first_verified or live <= previous["stored_live_step"]:
                raise ValueError("the normal resume has not advanced the independently checked state")
            anchor = scratch / "anchor"
            subprocess.run([decoder, "extract-prp-verified", str(p), prior_native, anchor],
                           check=True, stdout=subprocess.DEVNULL)
            raw = (anchor / f"prp-verified-{first_verified}.bin").read_bytes()
            if hashlib.sha256(raw).hexdigest() != previous["canonical_sha256"]["verified"]:
                raise ValueError("previous verified register differs from its CPU comparison")
            value = g.mpz.from_bytes(raw, "big")
            del raw
        value = advance(p, modulus, value, good - first_verified)
        verified = value.to_bytes((p + 7) // 8, "big")
        value = advance(p, modulus, value, live - good)
        current = value.to_bytes((p + 7) // 8, "big")
        hashes = {}
        for label, step, expected, command in (("verified", good, verified, "extract-prp-verified"),
                                                ("live", live, current, "extract-prp")):
            subprocess.run([decoder, command, str(p), pinned, scratch], check=True, stdout=subprocess.DEVNULL)
            canonical = scratch / f"prp-{label}-{step}.bin"
            if canonical.read_bytes() != expected:
                raise ValueError(f"all-byte {label} state differs from independent seed-3 computation")
            hashes[label] = hashlib.sha256(expected).hexdigest()
        sha = h.digest(pinned)
    log = (stage / "native.log").read_text()
    marks = [log.find(t) for t in ("Check passed! iter=23", "Injected error at iteration 36",
                                   "Check FAILED! iter=55", "Restore iter=23", "Check passed! iter=55")]
    if min(marks) < 0 or marks != sorted(marks):
        raise ValueError("could not establish the original native fault and recovery sequence")
    if not re.search(rf"\bInterrupted by user, state saved at iteration {live}\b", log + (
            (stage / "resume.log").read_text() if (stage / "resume.log").exists() else "")):
        raise ValueError("no native graceful-stop record at the decoded live step")
    record = {"exponent": p, "test": "base-3 Fermat PRP", "stock_binary_sha256": h.RUNTIME["prmers"],
              "original_seed": 3, "inject_step": 36, "failed_check_step": 55, "rollback_step": 23,
              "recovered_check_step": 55, "stored_live_step": live, "stored_verified_step": good,
              "block_size": block, "bytes_compared_per_register": len(current), "two_gmp_reductions_agree": True,
              "canonical_sha256": hashes, "native_sha256": sha, "native_elapsed_seconds": elapsed,
              "audit_wall_seconds": round(time.monotonic() - start, 3),
              "checked_utc": datetime.now(timezone.utc).isoformat(timespec="seconds")}
    if after is not None:
        record.update(previous_audit=after.name, previous_audit_sha256=h.digest(after),
                      replay_start=first_verified)
    out = stage / f"checked-{live}.json"
    h.write_json(out, record)
    print(out, flush=True)
    print(f"From seed 3 both full registers agree at steps {good} and {live}.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", type=Path, help="isolated M344700023 PRP fault-and-recovery run")
    parser.add_argument("decoder", type=Path)
    parser.add_argument("--after", type=Path, help="audit receipt for the previous, still retained native save")
    args = parser.parse_args()
    check(args.stage.resolve(), args.decoder.resolve(), 344700023, 55, args.after)
