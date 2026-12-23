"""Replay the Mac CPU/layout and interrupted-publication checks for the 24k CUDA checkpoint."""

import argparse
from contextlib import redirect_stderr, redirect_stdout
import io
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from unittest.mock import patch

import gmpy2
import colab_ll_continue as ll


def layout(root, seed):
    # Use the same pinned unpack, balance, standardize and pack routines as CUDA.
    # The host mode supplies the mathematical digit widths for its 20M real FFT.
    ll.bench.source(root, driver=ll.DRIVER.read_text(), with_resume=True)
    src = (root / "benchmark.cu").read_text()
    host = ("#include <cstdio>\n#include <cstdlib>\nunsigned* g_size1;\n" +
            src[src.index("int size(int pos)"):src.index("float lucas_square (")] + ll.DRIVER.read_text())
    (root / "layout.cpp").write_text(host)
    exe = root / "layout"
    subprocess.run(["c++", "-DCOLAB_LL_HOST_LAYOUT", "-std=c++17", "-O2", str(root / "layout.cpp"),
                    "-o", str(exe)], check=True)
    edges = root / "edge.le"
    for label in ("saved", "zero", "modulus minus one"):
        if label == "zero":
            with edges.open("wb") as fp:
                fp.truncate(ll.bench.WIDTH)
        elif label == "modulus minus one":
            edges.write_bytes(b"\xfe" + b"\xff" * (ll.bench.WIDTH - 2) + bytes([ll.TOP]))
        data = seed if label == "saved" else edges
        subprocess.run([str(exe), str(ll.BASE), str(ll.BASE + 1), str(data)], cwd=root, check=True)
        if (root / "roundtrip.le").read_bytes() != data.read_bytes():
            raise ArithmeticError(f"Full CUDALucas balanced digit round trip failed for {label}")
    print("Original CUDALucas digit routines round-tripped the full 24,000 input and two carry boundaries.")


def rejected(function):
    try:
        function()
    except (OSError, ValueError):
        return
    raise AssertionError("Expected checkpoint validation to fail")


def retention_checks(root):
    seed = root / "tiny-seed.le"
    anchor = (4).to_bytes(4, "little")
    seed.write_bytes(anchor)
    state = root / "tiny-chain"

    def drive(folder, until, keep=None):
        argv = ["continue", "--state", str(folder), "--seed", str(seed),
                "--until", str(until), "--segment-steps", "1", "--backend", "gmp"]
        if keep is not None:
            argv += ["--keep-residues", str(keep)]
        with patch.object(sys, "argv", argv), redirect_stdout(io.StringIO()):
            ll.main()

    def payloads(folder):
        return {int(p.parent.name[5:]) for p in folder.glob("step-*/residue.le")}

    with patch.multiple(ll.bench, P=31, WIDTH=4), patch.multiple(
            ll, BASE=0, TOP=127, KNOWN={0: ll.digest(anchor)}):
        with redirect_stderr(io.StringIO()):
            try:
                drive(state, 1, 1)
            except SystemExit as exc:
                assert exc.code == 2 and not state.exists()
            else:
                raise AssertionError("Accepted retention below two")
        drive(state, 1)
        drive(state, 4, 2)
        assert payloads(state) == {0, 1, 3, 4}
        drive(state, 5)
        assert payloads(state) == {0, 1, 3, 4, 5}
        first_records = {p: p.read_bytes() for p in state.glob("step-*/*") if p.name != "residue.le"}
        trim = ll.ResidueRetention.trim

        def crash_before_trim(retention, tip):
            if tip["step"] == 6:
                raise OSError("interrupted before pruning")
            trim(retention, tip)

        with patch.object(ll.ResidueRetention, "trim", crash_before_trim):
            rejected(lambda: drive(state, 6, 2))
        assert payloads(state) == {0, 1, 3, 4, 5, 6} and ll.latest(state, None)[0]["step"] == 6
        for step in (6, 4, 3):  # Published tip, surviving backup, obsolete candidate.
            path = ll.directory(state, step) / "residue.le"
            original = path.read_bytes()
            path.write_bytes(bytes([original[0] ^ 1]) + original[1:])
            rejected(lambda: drive(state, 6, 2))
            assert payloads(state) == {0, 1, 3, 4, 5, 6}
            path.write_bytes(original)
        drive(state, 6, 2)
        assert payloads(state) == {0, 1, 4, 5, 6}
        checkpoint_sync = ll.sync_dir

        def crash_after_unlink(folder):
            if folder == ll.directory(state.resolve(), 4):
                raise OSError("interrupted after pruning one payload")
            checkpoint_sync(folder)

        with patch.object(ll, "sync_dir", crash_after_unlink):
            rejected(lambda: drive(state, 7, 2))
        drive(state, 7, 2)
        assert payloads(state) == {0, 1, 5, 6, 7}
        assert all(p.read_bytes() == expected for p, expected in first_records.items())
        assert len(list(state.glob("step-*/receipt.json"))) == len(list(state.glob("step-*/native.log"))) == 8
        assert seed.read_bytes() == anchor

        copied = root / "copied-chain"
        shutil.copytree(state, copied, ignore=shutil.ignore_patterns(".residue-retention-id", ".writer.lock"))
        drive(copied, 10, 2)
        assert payloads(copied) == {0, 1, 5, 6, 7, 9, 10}
        assert ll.latest(copied, None)[0]["step"] == 10
    print("Offline retention checks passed for opt-in, bounds, ownership, corruption, interruption and restart.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=Path, nargs="?")
    parser.add_argument("--offline", action="store_true",
                        help="run local retention checks and optional seed arithmetic without downloading CUDA source")
    args = parser.parse_args()
    if args.seed is None and not args.offline:
        parser.error("a seed is required for the CUDA host-layout replay")
    with tempfile.TemporaryDirectory() as scratch:
        root = Path(scratch)
        retention_checks(root)
        if args.seed is None:
            return
        if not args.offline:
            layout(root, args.seed.resolve())
        state = root / "state"
        state.mkdir()
        parent, raw = ll.latest(state, args.seed)
        mask = (gmpy2.mpz(1) << ll.bench.P) - 1
        for step in (24001, 24002):
            square = gmpy2.square(gmpy2.mpz.from_bytes(raw, "little"))
            folded = (square >> ll.bench.P) + (square & mask) - 2
            if folded >= mask:
                folded -= mask
            if folded < 0:
                folded += mask
            ordinary = ll.advance_gmp(raw)
            if ordinary != folded.to_bytes(ll.bench.WIDTH, "little"):
                raise ArithmeticError("Ordinary remainder and Mersenne folding differ")
            if step == 24002:
                with patch.object(ll.os, "rename", side_effect=OSError("simulated interruption")):
                    rejected(lambda: ll.publish(state, step, ordinary, parent, "GMP", "test"))
                assert ll.latest(state, None)[0] == parent
            ll.publish(state, step, ordinary, parent, "GMP", "test")
            parent, raw = ll.latest(state, None)
            assert parent["step"] == step and parent["little_sha256"] == ll.KNOWN[step]
        tail = ll.directory(state, 24002)
        payload = tail / "residue.le"
        with payload.open("r+b") as fp:
            fp.write(bytes([raw[0] ^ 1]))
        rejected(lambda: ll.latest(state, None))
        with payload.open("r+b") as fp:
            fp.write(raw[:1])
        item = json.loads((tail / "receipt.json").read_bytes())
        item["parent_step"] = 24000
        (tail / "receipt.json").write_text(json.dumps(item))
        rejected(lambda: ll.latest(state, None))
        print("GMP steps 24,001 and 24,002 matched independent folding and the pinned full SHA-256s.")
        print("Auto-resume retained the last complete segment after interruption and rejected corrupted data and ancestry.")


if __name__ == "__main__":
    main()
