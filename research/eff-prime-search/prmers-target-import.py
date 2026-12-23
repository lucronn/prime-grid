"""Export one checked, unshifted M344700023 Mlucas LL archive to a canonical residue."""

import argparse
import hashlib
import json
import struct
from pathlib import Path


P = 344700023
WIDTH = (P + 7) // 8


def read_state(source, known_digest, exponent=P, fft_k=20480):
    width = (exponent + 7) // 8
    raw = source.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if digest != known_digest or len(raw) != 10 + width + 37:
        raise ValueError("native archive identity or length mismatch")
    test, modulus, step = struct.unpack_from("<BBQ", raw)
    if (test, modulus) != (1, 1) or step > exponent - 2:
        raise ValueError("unexpected Mlucas test, modulus or iteration")
    little = raw[10:10 + width]
    value = int.from_bytes(little, "little")
    trailer = raw[10 + width:]
    expected = [value % (1 << 64), value % (2**35 - 1), value % (2**36 - 1)]
    observed = [int.from_bytes(trailer[a:b], "little") for a, b in [(0, 8), (8, 13), (13, 18)]]
    if expected != observed or value >= (1 << exponent) - 1:
        raise ValueError("native checksum or canonical value mismatch")
    if int.from_bytes(trailer[18:21], "little") != fft_k or any(trailer[21:]):
        raise ValueError("unexpected FFT length, residue shift or native error counters")
    return step, little


def export(source, directory, known_digest):
    step, little = read_state(source, known_digest)
    canonical = little[::-1]
    directory.mkdir(parents=True, exist_ok=True)
    out = directory / f"expected-{step}.bin"
    if out.exists():
        if out.read_bytes() != canonical:
            raise ValueError(f"existing reference disagrees: {out}")
    else:
        with out.open("xb") as handle:
            handle.write(canonical)
    print(json.dumps({"step": step, "native_sha256": known_digest, "canonical_bytes": len(canonical),
                      "canonical_sha256": hashlib.sha256(canonical).hexdigest(),
                      "low64": f"{int.from_bytes(little[:8], 'little'):016X}"}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("native_sha256")
    args = parser.parse_args()
    export(args.source, args.directory, args.native_sha256)
