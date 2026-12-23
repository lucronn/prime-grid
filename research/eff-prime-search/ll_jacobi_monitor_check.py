"""Exercise the independent PrMers observer on isolated, stock-format native saves."""
import argparse
import ctypes
import os
from pathlib import Path
import subprocess
import tempfile
import time
import zlib
from types import SimpleNamespace
from unittest.mock import patch

import ll_jacobi_monitor as m


h = m.h


def clonefile(src, dst):
    libc = ctypes.CDLL(None, use_errno=True)
    if libc.clonefile(os.fsencode(src), os.fsencode(dst), 0):
        raise OSError(ctypes.get_errno(), "APFS clonefile failed")


def result(res64):
    row = {"status": "C", "exponent": h.P, "worktype": "LL", "res64": res64,
           "errors": {"gerbicz": 0}, "shift-count": 0, "fft-length": 20971520,
           "program": {"name": "prmers", "version": h.RELEASE},
           "os": {"os": "macOS", "architecture": "arm64"}, "timestamp": "2026-12-09 05:00:00"}
    fields = [h.P, "LL", "", "", res64, "", 0, 20971520, "gerbicz:0", "prmers",
              h.RELEASE, "", "", "macOS", "arm64", row["timestamp"]]
    row["checksum"] = {"version": 1, "checksum": f"{zlib.crc32(';'.join(map(str, fields)).encode()):08X}"}
    assert h.terminal_row(row)
    return row


def exercise(scratch, decoder, archive):
    stage, state = scratch / "handoff", scratch / "observer"
    run = stage / "production"
    run.mkdir(parents=True)
    args = ["/bin/zsh", str(Path(__file__).with_name("ll_jacobi_monitor.zsh")),
            "--handoff", stage, "--state", state, "--decoder", decoder]

    def once():
        subprocess.run(args + ["--once"], check=True)

    def native(value, step, target):
        with tempfile.TemporaryDirectory(dir=scratch) as td:
            tmp = Path(td)
            payload = tmp / "value.bin"
            with payload.open("wb") as out:
                out.seek(h.WIDTH - 1)
                out.write(bytes([value]))
            subprocess.run([decoder, "create", str(h.P), str(step), payload, tmp], check=True,
                           stdout=subprocess.DEVNULL)
            os.replace(tmp / h.NAME, target)

    once()
    assert not state.exists()
    match = {"exponent": h.P, "full_bytes_matched": h.WIDTH, "canonical_sha256": "a"*64, "gpu_step": 1}
    h.write_json(run / "seed.json", {"exponent": h.P, "step": 0})
    h.write_json(run / "matched.json", match)
    current = run / h.NAME
    if archive:
        match.update(gpu_step=12096, canonical_sha256="967ea35bfa5e3447b3325f8dff276422f786f2d5265bd9b70e7734d2ab4ae864")
        h.write_json(run / "matched.json", match)
        clonefile(archive, current)
        once()
        good = h.read_json(state / "last-good.json")
        assert good["status"] == "passed" and good["canonical_sha256"] == match["canonical_sha256"]
        print("PASS historical step 12,096 matched its independent CPU hash and both Jacobi signs", flush=True)
        return
    # A genuine canonical state s1=14 keeps these multi-gigabyte native fixtures
    # fast. The artificial step numbers exercise routing, never primality evidence.
    native(14, 10, current)
    with patch.object(m.shutil, "disk_usage", return_value=SimpleNamespace(free=h.SIZE)):
        assert m.supervise(stage, state, True, decoder) == 0
    assert not list((state / "checks").glob("*.json")) and current.is_file()
    once()
    good = h.read_json(state / "last-good.json")
    assert good["step"] == 10 and good["status"] == "passed"
    retained = state / good["canonical_file"]
    assert retained.stat().st_size == h.WIDTH and h.digest(retained) == good["canonical_sha256"]
    assert [x["jacobi"] for x in good["symbols"]] == [-1, 1]
    count = lambda: len(list((state / "checks").glob("*.json")))
    once()
    assert count() == 1
    clonefile(current, run / (h.NAME + ".old"))
    once()
    assert count() == 2 and any(h.read_json(p)["status"] == "duplicate" for p in (state/"checks").glob("*.json"))
    print("PASS native CRC, decoding, compact recovery, duplicate inode and duplicate content", flush=True)
    with current.open("r+b") as f:
        f.seek(-1, os.SEEK_END)
        byte = f.read(1)
        f.seek(-1, os.SEEK_END)
        f.write(bytes([byte[0] ^ 1]))
    once()
    assert "CRC" in h.read_json(state / "alert.json")["detail"]
    native(3, 10, current)
    once()
    alert = h.read_json(state / "alert.json")
    assert alert["status"] == "inconsistent_residue" and alert["conflicting_checkpoint"] == good["canonical_sha256"]
    native(2, 11, current)
    once()
    assert h.read_json(state / "alert.json")["status"] == "fixed_point"
    assert h.read_json(state / "last-good.json") == good
    idx = m.classify(11, 1, 25, list(m.ll_jacobi.check_symbols(11, 1, 25)))
    assert idx == "verified_factor" and pow(2, 11, 23) == 1
    assert m.classify(7, 5, 0, list(m.ll_jacobi.check_symbols(7, 5, 0))) == "passed"
    assert m.classify(7, 4, 0, list(m.ll_jacobi.check_symbols(7, 4, 0))) == "leads_to_fixed_point"
    print("PASS corrupted native CRC, sign mismatch, conflicting same-step save, fixed point and divisor control", flush=True)
    native(14, h.P - 2, scratch / "final")
    writing = run / (h.NAME + ".new")
    os.link(scratch / "final", writing)
    proc = subprocess.Popen(args)
    try:
        # Wait until this observer holds the final writing inode. Then mimic a
        # commit and terminal cleanup coalescing into the same directory event.
        for _ in range(100):
            listing = subprocess.run(["/usr/sbin/lsof", "-a", "-p", str(proc.pid), str(writing)],
                                     capture_output=True)
            if listing.returncode == 0:
                break
            if proc.poll() is not None:
                raise AssertionError("observer exited during final save")
            time.sleep(0.05)
        else:
            raise AssertionError("observer did not pin the final inode")
        (scratch / "final").unlink()
        row = result("000000000000000e")
        os.replace(writing, current)
        current.unlink()
        h.write_json(run / f"{h.P}_ll_result.json", row)
        h.write_json(stage / "terminal.json", {"exponent": h.P, "stock_ll_result": row})
        assert proc.wait(timeout=60) == 0
    finally:
        if proc.poll() is None:
            proc.terminate()
            proc.wait()
    coverage = h.read_json(state / "terminal-coverage.json")
    assert coverage["observation"] == "passed" and coverage["last_good_step"] == h.P-2, coverage
    assert len(list(state.glob("good-*.bin"))) == 1
    rollback = h.read_json(state / "before-first-alert.json")
    assert rollback["step"] == 10 and h.digest(state / rollback["canonical_file"]) == good["canonical_sha256"]
    before_final = h.read_json(state / "before-final.json")
    assert before_final["step"] == 10 and os.path.samefile(state / rollback["canonical_file"], state / before_final["canonical_file"])
    h.write_json(stage / "terminal.json", {"exponent": h.P, "stock_ll_result": result("00000000000000ff")})
    once()
    assert h.read_json(state / "alert.json")["status"] == "terminal_result_disagreement"
    (run / "worktodo.txt").write_text("Test=7\n")
    assert subprocess.run(args + ["--once"], capture_output=True).returncode != 0
    print("PASS pinned terminal inode after cleanup, terminal stock residue disagreement and wrong assignment", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="use the known step-12096 native archive")
    parser.add_argument("--decoder", type=Path, default=m.HANDOFF / "mlucas_export_marin")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="jacobi-observer-controls-") as directory:
        exercise(Path(directory), args.decoder, args.archive)
