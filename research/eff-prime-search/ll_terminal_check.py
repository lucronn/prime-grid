"""Run the local terminal handoff with the installed GPU client on a known prime and composite.

Use a new evidence directory. This skips the four preliminary factoring bands
and uses a separately computed GMP checkpoint two updates before each endpoint.
All result handling, checkpoint decoding and the positive-triggered CPU run use
the production code. The fixture has no access to launchd's retirement calls.
"""
import argparse
import fcntl
import json
from pathlib import Path
import shutil
import subprocess
import time
from types import SimpleNamespace
from unittest.mock import patch

import gmpy2
import ll_terminal as terminal
import prmers_handoff as h


class Control(h.Handoff):
    def gate(self):
        return "ready", 80

    def retire_cpu(self):
        pass


def check(root, installed, p):
    study = root / str(p)
    stage = study / "prmers-handoff"
    run = stage / "production"
    run.mkdir(parents=True)
    cpu = study / "mlucas"
    cpu.mkdir()
    shutil.copy2(installed / "mlucas" / "Mlucas", cpu)
    (cpu / "mlucas.cfg").write_text("21.0.2\n      2  msec/iter =  0.03125  "
        "ROE[avg,max] = [0.000000551, 0.000000715]  radices = 8 8 16 0 0 0 0 0 0 0 0 0\n")
    common = study / "mfakto-78"
    common.mkdir()
    shutil.copy2(installed / "mfakto-78/followup.py", common)
    worker = Control(stage, 80)
    worker.backup = installed / "prmers-ll"
    worker.converter = installed / "prmers-handoff/mlucas_export_marin"
    width, step = (p+7)//8, p-4
    residue, modulus = gmpy2.mpz(4), (gmpy2.mpz(1) << p)-1
    for _ in range(step):
        residue = (residue*residue-2) % modulus
    anchor = study / "gmp-anchor.be"
    anchor.write_bytes(residue.to_bytes(width, "big"))
    subprocess.run([worker.converter, "create", str(p), str(step), anchor, run], check=True)
    for _ in range(2):
        residue = (residue*residue-2) % modulus
    name = f"llunsafe_m_{p}.ckpt"
    size = (run / name).stat().st_size
    h.write_json(run / "seed.json", {"exponent": p, "step": step, "source": str(anchor)})
    h.write_json(run / "matched.json", {"exponent": p, "gpu_step": step})
    clock = SimpleNamespace(monotonic=time.monotonic, sleep=lambda delay: time.sleep(min(delay, 0.3)))
    with patch.multiple(h, P=p, NAME=name, SIZE=size, WIDTH=width, GPU_FFT_WORDS=1024,
                        CPU_FFT_K=2, CPU_THREADS=1, time=clock), (stage / "handoff.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        worker.run_locked(lock.fileno())
        record = h.read_json(stage / "terminal.json")
        sealed = terminal.read_evidence(run, p)
        expected = residue.to_bytes(width, "big")
        assert (run / "terminal-evidence" / f"expected-{p-2}.bin").read_bytes() == expected
        assert not (run / name).exists()
        assert record["stock_ll_result"] == worker.result()
        assert sealed["first_stock_result"]["status"] == record["stock_ll_result"]["status"]
        if p == 21701:
            assert record["disposition"] == "prime_report_pending_confirmation"
            confirmed = h.read_json(stage / "independent-ll/confirmation.json")
            assert confirmed["status"] == "locally_confirmed_prime" and confirmed["bytes_compared"] == width
            assert confirmed["gpu_full_residue_agrees"] and confirmed["residue"]["zero"]
            changed = dict(record["stock_ll_result"], status="C")
            assert h.terminal_row(changed, p) and terminal.disposition(changed, sealed) == "conflicting_terminal_evidence"
        else:
            assert record["disposition"] == "composite" and not (stage / "independent-ll").exists()
        print(json.dumps({"exponent": p, "stock_status": record["stock_ll_result"]["status"],
                          "matching_bytes": len(expected), "sha256": sealed["residue"]["canonical_sha256"]}), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("evidence", type=Path)
    parser.add_argument("--installed", type=Path, default=Path.home() / "Library/Application Support/eff-prime-search")
    args = parser.parse_args()
    args.evidence.mkdir(mode=0o700)
    for exponent in (21701, 25633):
        check(args.evidence, args.installed, exponent)
