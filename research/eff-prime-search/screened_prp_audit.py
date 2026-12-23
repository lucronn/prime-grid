"""Compare both registers of a fresh Marin PRP checkpoint to squaring from seed 3."""
import argparse
from datetime import datetime, timezone
import hashlib
from pathlib import Path
import subprocess
import tempfile
import time

import gmpy2

from prmers_handoff import digest, read_json, write_json


def advance(value, p, modulus, start, end, checks):
    for step in range(start + 1, end + 1):
        square = gmpy2.square(value)
        # 2^p = 1 mod M; two p-bit halves sum to less than 2M.
        value = (square & modulus) + (square >> p)
        if value >= modulus:
            value -= modulus
        if step in checks and value != square % modulus:
            raise ArithmeticError(f"Mersenne folding differs from ordinary GMP division at {step}")
    return value


def check(p, stage, decoder, first):
    if not (3 <= p <= 0xffffffff and p % 2 and 0 < first <= p):
        raise ValueError("invalid PRP exponent or first checkpoint")
    start = time.monotonic()
    modulus = (gmpy2.mpz(1) << p) - 1
    checks = {step for step in (min(32, first), first) if step > 0}
    value = advance(gmpy2.mpz(3), p, modulus, 0, first, checks)
    deadline = time.monotonic() + 600
    while not (stage / "fresh.json").is_file() and time.monotonic() < deadline:
        time.sleep(1)
    fresh = read_json(stage / "fresh.json")
    if not fresh or fresh.get("exponent") != p or fresh.get("source") != "stock fresh seed 3":
        raise ValueError("missing or mismatched fresh-run receipt")
    verified, live = fresh["verified_step"], fresh["step"]
    if not first <= verified <= live <= p:
        raise ValueError("unexpected native checkpoint positions")
    width = (p + 7) // 8
    previous = first
    hashes = {}
    with tempfile.TemporaryDirectory(dir=stage) as tmp:
        temp = Path(tmp)
        # Pin the original save across any later native checkpoint rotation.
        native = temp / "pinned.ckpt"
        native.hardlink_to(stage / f"m_{p}.ckpt")
        if digest(native) != fresh["checkpoint_sha256"]:
            raise ValueError("saved native state differs from the qualification receipt")
        checks.update((verified, live))
        for command, label, step in (("extract-prp-verified", "verified", verified),
                                     ("extract-prp", "live", live)):
            value = advance(value, p, modulus, previous, step, checks)
            previous = step
            expected = value.to_bytes(width, "big")
            subprocess.run([decoder, command, str(p), native, temp], check=True,
                           stdout=subprocess.DEVNULL)
            actual = temp / f"prp-{label}-{step}.bin"
            if actual.read_bytes() != expected:
                raise ValueError(f"full {label} register differs at step {step}")
            hashes[label] = hashlib.sha256(expected).hexdigest()
        receipt = {"exponent": p, "seed": 3, "verified_step": verified, "live_step": live,
                   "bytes_compared_per_register": width, "canonical_sha256": hashes,
                   "native_sha256": fresh["checkpoint_sha256"], "decoder_sha256": digest(decoder),
                   "ordinary_remainder_checked_at": sorted(checks),
                   "seconds": round(time.monotonic() - start, 3),
                   "checked_utc": datetime.now(timezone.utc).isoformat(timespec="seconds")}
    write_json(stage / "independent-prefix.json", receipt)
    print(f"Both full registers agree with GMP at steps {verified} and {live}.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exponent", type=int)
    parser.add_argument("stage", type=Path)
    parser.add_argument("decoder", type=Path)
    parser.add_argument("--first", type=int, required=True)
    args = parser.parse_args()
    check(args.exponent, args.stage.resolve(), args.decoder.resolve(), args.first)
