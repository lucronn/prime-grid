"""Export a saved M344700023 Colab continuation for Mlucas 21.0.2 on the Mac.

  python3 colab_ll_export_mlucas.py --state /path/to/ll --out /scratch/p344700023

The default is the newest committed step. Use --step to select a retained
earlier checkpoint. The output is an unshifted LL save for the 20M FFT.
"""

import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import struct
import tempfile

import colab_ll_continue as ll


def export(state, out, step=None):
    with (state / ".writer.lock").open("a+b") as lock:
        fcntl.flock(lock, fcntl.LOCK_SH | fcntl.LOCK_NB)
        receipt, raw = ll.latest(state, None)
        if step is not None and step != receipt["step"]:
            if not ll.BASE <= step < receipt["step"]:
                raise ValueError("Requested step is outside the committed chain")
            path = ll.directory(state, step) / "receipt.json"
            receipt = json.loads(path.read_bytes())
            raw = ll.read_checkpoint(state, receipt)

    value = int.from_bytes(raw, "little")
    residues = [int.from_bytes(raw[:8], "little"), value % (2**35 - 1), value % (2**36 - 1)]
    # Native Mlucas LL/Mersenne header, residue, three checksums, FFT length
    # in K doubles, then zero shift and zero historical native error counters.
    header = struct.pack("<BBQ", 1, 1, receipt["step"])
    trailer = b"".join(v.to_bytes(n, "little") for v, n in zip(residues, (8, 5, 5)))
    trailer += (20480).to_bytes(3, "little") + bytes(16)
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as temp:
        pending = Path(temp) / "save"
        sha = hashlib.sha256()
        with pending.open("xb") as dest:
            for part in (header, raw, trailer):
                dest.write(part)
                sha.update(part)
            dest.flush()
            os.fsync(dest.fileno())
        try:
            os.link(pending, out)
        except FileExistsError:
            with out.open("rb") as existing:
                if hashlib.file_digest(existing, "sha256").digest() != sha.digest():
                    raise ValueError(f"Different file already exists at {out}") from None
        ll.sync_dir(out.parent)
    return {"exponent": ll.bench.P, "step": receipt["step"], "bytes": len(header) + len(raw) + len(trailer),
            "little_sha256": receipt["little_sha256"], "canonical_sha256": receipt["canonical_sha256"],
            "native_sha256": sha.hexdigest(), "low64": f"{residues[0]:016X}"}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--state", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--step", type=int)
    args = parser.parse_args()
    print(json.dumps(export(args.state, args.out, args.step), indent=2))
