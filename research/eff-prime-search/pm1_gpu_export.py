"""Export a verified shift-zero Mlucas P-1 stage-one residue for PrMers stage two.

The .save has PrMers' stock serialization. The manifest names the program that
computed its residue. Both residue digests cover exactly ceil(exponent/8) bytes
including zero padding. They use big-endian and little-endian order respectively.
"""

import argparse
import errno
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import time

from pminus1_stage2 import B1, FIRST, P, ROOT, SECOND, assignment, digest, header, logged_nf, verify_product


CHECKSUM_MODULUS = 4294967291
CHUNK = 256 * 1024
PRMERS_COMMIT = "aa48ff32564597ce6b1f0e48a0b0dabf43c1835a"


def checked_predecessor(root, p, fft, depth):
    source, stage = root / FIRST, root / SECOND
    record = json.loads((stage / "predecessor.json").read_bytes())
    row = logged_nf(source, p, fft, 0)
    steps = verify_product(source / f"p{p}.s1_prod", p)
    if (row is None or record.get("stage_one") != row or
            record.get("assignment") != assignment(p, depth).strip() or
            type(record.get("completed_bits")) is not int or record["completed_bits"] != steps or
            type(record.get("gcd")) is not int or record["gcd"] != 1 or
            not re.fullmatch(r"[0-9A-F]{16}", record.get("res64") or "") or
            not re.fullmatch(r"[a-f0-9]{64}", record.get("sha256") or "") or
            record.get("source_save", f"p{p}.s1") not in (f"p{p}.s1", f"p{p}", f"q{p}")):
        raise ValueError("stage-one receipt does not match the native result, assignment or exponent")
    terminal = (rf"M{p} S1 bit = {steps} \[100\.00% complete\][^\n]*Res64: {record['res64']}\."
                r"[^\n]*Residue shift count = 0\.")
    if not re.search(terminal, (source / f"p{p}.stat").read_text(errors="replace")):
        raise ValueError("stage-one receipt and terminal log fingerprint disagree")
    return record


def copy_checkpoint(root, p, record, target):
    stage, source = root / SECOND, root / FIRST
    names = (f"p{p}.s1", f"p{p}", f"q{p}")
    # Native stage two may already have advanced either of its rolling saves.
    # Match the snapshot digest, even if a rolling save changed during the copy.
    for folder in (source, stage):
        for name in names:
            path = folder / name
            if header(path) != (3, 1, record["completed_bits"]):
                continue
            try:
                shutil.copyfile(path, target)
            except FileNotFoundError:
                continue
            if digest(target) == record["sha256"]:
                return
    raise ValueError("no native checkpoint matches the verified terminal SHA-256")


def write_save(snapshot, output, p):
    size = (p + 7) // 8
    big_hash = hashlib.sha256()
    little_hash = hashlib.sha256()
    remainder = 0
    started = False
    with snapshot.open("rb") as src, output.open("xb") as out:
        src.seek(10)
        remaining = size
        while remaining:
            take = min(remaining, CHUNK)
            block = src.read(take)
            if len(block) != take:
                raise ValueError("short native residue")
            little_hash.update(block)
            remaining -= take
        out.write(f"METHOD=P-1; B1={B1}; N=2^{p}-1; X=0x".encode())
        remaining = size
        while remaining:
            take = min(remaining, CHUNK)
            remaining -= take
            src.seek(10 + remaining)
            block = src.read(take)[::-1]
            big_hash.update(block)
            remainder = ((remainder * pow(256, take, CHECKSUM_MODULUS) +
                          int.from_bytes(block, "big")) % CHECKSUM_MODULUS)
            digits = block.hex()
            if not started:
                digits = digits.lstrip("0")
                started = bool(digits)
            out.write(digits.encode("ascii"))
        if not started:
            raise ValueError("zero stage-one residue")
        checksum = B1 * (pow(2, p, CHECKSUM_MODULUS) - 1) * remainder % CHECKSUM_MODULUS
        out.write(f"; CHECKSUM={checksum}; PROGRAM=PrMers; X0=0x3; Y=0x0; Y0=0x0; WHO=; TIME=;\n".encode())
        out.flush()
        os.fsync(out.fileno())
    return {"checksum": checksum, "residue_bytes": size,
            "residue_sha256_be": big_hash.hexdigest(), "residue_sha256_le": little_hash.hexdigest()}


def export(root, output, p=P, fft=20*1024*1024, depth=76):
    record = checked_predecessor(root, p, fft, depth)
    name = f"resume_p{p}_B1_{B1}.save"
    with tempfile.TemporaryDirectory(prefix=".pm1-export-", dir=output.parent) as tmp:
        tmp = Path(tmp)
        snapshot = tmp / "checkpoint"
        copy_checkpoint(root, p, record, snapshot)
        verifier = root / SECOND / "checkpoint-gcd"
        checked = subprocess.check_output([verifier, str(p), str(record["completed_bits"]),
                                           str(fft), snapshot], text=True).split()
        if checked != [record["res64"], "1"]:
            raise ValueError("independent native checkpoint checksums or GCD disagree with the receipt")
        pending = tmp / "publish"
        pending.mkdir()
        details = write_save(snapshot, pending / name, p)
        result = {
            "format": "PrMers GMP-ECM P-1 .save", "format_commit": PRMERS_COMMIT,
            "source_program": record["stage_one"]["program"], "exponent": p, "B1": B1,
            "mlucas_exponent_over_fresh_prmers": 2 * 10007 * 10009 * 10037,
            "completed_bits": record["completed_bits"], "gcd": 1, "res64": record["res64"],
            "checkpoint_sha256": record["sha256"], "save_name": name, "save_sha256": digest(pending / name),
            **details,
        }
        with (pending / "export.json").open("x") as out:
            json.dump(result, out, indent=2)
            out.write("\n")
            out.flush()
            os.fsync(out.fileno())
        try:
            pending.rename(output)
        except OSError as exc:
            if exc.errno not in (errno.EEXIST, errno.ENOTEMPTY):
                raise
            if (json.loads((output / "export.json").read_bytes()) != result or
                    digest(output / name) != result["save_sha256"]):
                raise ValueError(f"existing output differs from verified export: {output}") from exc
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--output", type=Path, help="dedicated directory for the .save and export.json")
    parser.add_argument("--exponent", type=int, default=P)
    parser.add_argument("--fft", type=int, default=20*1024*1024)
    parser.add_argument("--depth", type=int, default=76)
    parser.add_argument("--wait-seconds", type=int, default=0, metavar="SECONDS",
                        help="wait up to this long for the verified stage-one receipt")
    args = parser.parse_args()
    if args.wait_seconds < 0:
        parser.error("--wait-seconds must be nonnegative")
    if args.wait_seconds:
        stage = args.root / SECOND
        deadline = time.monotonic() + args.wait_seconds
        print(f"Waiting up to {args.wait_seconds}s for {stage / 'predecessor.json'}", flush=True)
        while not (stage / "predecessor.json").is_file():
            if (stage / "verified-factor.json").is_file():
                print(f"Factor receipt available in {stage}; stage-one export skipped.", flush=True)
                return
            remaining = deadline - time.monotonic()
            if remaining <= 0:
                raise SystemExit("Stage-one receipt did not arrive before the deadline.")
            time.sleep(min(30, remaining))
    output = args.output or args.root / "pm1-gpu-export"
    result = export(args.root, output, args.exponent, args.fft, args.depth)
    print(json.dumps({"directory": str(output), **result}, indent=2))


if __name__ == "__main__":
    main()
