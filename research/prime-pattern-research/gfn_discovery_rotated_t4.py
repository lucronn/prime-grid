"""Preflight and supervise one free T4 trial of the fourth-power square against K."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from hashlib import sha256
from pathlib import Path
import re
from subprocess import run
import sys
from tempfile import TemporaryDirectory

import gfn_t4


DRIVER = Path(__file__).name
UNIT = "gfn_discovery_rotated_trial.cu"
ARM = "gfn_discovery_rotated_arm.cuh"
SENSOR = "gfn_warp_sensor.cuh"


def arm_header(mode):
    """Inline project headers once per namespace, keeping runtime headers at file scope."""
    import gfn_discovery_rotated_checkpoint as cp
    from gfn_discovery_parity_launch import segment
    from gfn_discovery_rotated_schedule import RADIX, schedule
    from gfn_discovery_rotated_joint import sources
    import gfn_discovery_middle_reference as incumbent
    from gfn_discovery_parity_schedule import schedule as parity_header, exponent_head

    if mode == "both":
        p = cp.plan(RADIX)
        header = schedule()
    else:
        assert mode == "control"
        p = cp.control_plan()
        header = parity_header(p).replace(exponent_head(p), incumbent.exponent(p))
        incumbent.check_header(header)

    files = sources(mode, p.radix)
    del files["square.cu"]
    files[cp.boundary.TABLES] = cp.tables(p)
    files[cp.CONSTANTS] = cp.constants(p)
    files[cp.WEIGHTS] = cp.ordinary.carry_table(p.radix, from_witness=True)
    files["gfn_discovery_parity_segment.cuh"] = segment()
    for name in (cp.HEADER, "gfn_discovery_boundary.cuh", "gfn_discovery_rotated_compare.h",
                 "gfn_discovery_ordinary_compare.h", "gfn_discovery_ordinary_carry.cuh",
                 "gfn_discovery_ordinary_ntt.cuh"):
        files[name] = (gfn_t4.DIR/name).read_text()

    used = set()
    def expand(name):
        if name in used:
            return ""
        used.add(name)
        text = files[name].replace("#pragma once", "")
        return re.sub(r'^#include [<"](gfn_[^>"]+)[>"]\s*$', lambda m: expand(m[1])+"\n",
                      text, flags=re.MULTILINE)

    roots = ("gfn_discovery_parity_segment.cuh", cp.HEADER, "gfn_discovery_rotated_compare.h",
             "gfn_discovery_ordinary_carry.cuh", "gfn_discovery_ordinary_ntt.cuh")
    result = "\n".join(expand(name) for name in roots)
    assert used == set(files)
    unit = (gfn_t4.DIR/UNIT).read_text()
    for include in re.findall(r"^#include (.+)$",result,re.MULTILINE):
        assert "#include "+include in unit, include
    return re.sub(r"^#include .+$", "", result, flags=re.MULTILINE)+"\nusing timing::U;\n"+header


class Trial(gfn_t4.Trial):
    name = "gfn-discovery-rotated-pair"
    identity = dict(calibration=name, inputs=[484, 54074008816], offsets=[29,1613,3197],
                    steps=[1584,1584,1537], orders=["KB","BK","BK","KB","KB","BK"])
    driver = DRIVER
    files = (DRIVER, gfn_t4.DRIVER, UNIT, ARM, SENSOR, "incumbent.h", "fourth.h")
    window = 780
    success = "PASS ROTATED PAIR"

    @staticmethod
    def payload():
        data = {name: (gfn_t4.DIR/name).read_text() for name in (DRIVER,gfn_t4.DRIVER,UNIT,ARM,SENSOR)}
        data["incumbent.h"] = arm_header("control")
        data["fourth.h"] = arm_header("both")
        return data

    @staticmethod
    def build(compiler, local_gmp):
        command = gfn_t4.build(compiler, local_gmp)
        index = command.index("gfn_product.cu")
        command[index:index+2] = ["-Xptxas=-v", UNIT, "-ldl"]
        command.remove(f"-DQUARTET_ODD={gfn_t4.ODD}")
        return command


def preflight(data):
    from gfn_discovery_match_preflight import DECLARATIONS
    from gfn_discovery_shift_launch import CLANG, EXTRA, HOST, RUNTIME, SHUFFLE, STUB, WARP
    from gfn_dither_columns_ptx import kernel_bodies

    with TemporaryDirectory() as temp:
        folder = Path(temp)
        for name, body in data.items():
            (folder/name).write_text(body)
        worker = f"""
from {Path(DRIVER).stem} import Trial
assert Trial.files == {Trial.files!r}
assert Trial.identity == {Trial.identity!r}
assert Trial.build('g++-13', True) == {Trial.build('g++-13', True)!r}
assert Trial.build('g++', False) == {Trial.build('g++', False)!r}
"""
        run([sys.executable, "-B", "-E", "-S", "-c", worker], cwd=folder, check=True, timeout=15)
        funnel = """
__device__ inline unsigned __funnelshift_l(unsigned low, unsigned high, unsigned shift) {
    unsigned result;
    asm("shf.l.wrap.b32 %0, %1, %2, %3;" : "=r"(result) : "r"(low), "r"(high), "r"(shift));
    return result;
}
"""
        (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA+SHUFFLE+HOST+DECLARATIONS+funnel)
        (folder/"cooperative_groups.h").write_text(STUB)
        (folder/"sys").mkdir()
        (folder/"sys/random.h").write_text("#pragma once\n")
        flags = ["-isystem", "/opt/homebrew/include"]
        run([CLANG, "-std=c++17", "-I.", "-x", "cuda", "--cuda-gpu-arch=sm_75",
             "-nocudainc", "-nocudalib", "-fsyntax-only", *flags, UNIT],
            cwd=folder, check=True, timeout=60)
        kernels = list(kernel_bodies(folder, f"#include <{UNIT}>\n", *flags))
        assert len(kernels)==len({k for k, _, _ in kernels})==38
        for name in ("control", "proposal"):
            entries = [(symbol, body, ops) for symbol, body, ops in kernels if name in symbol]
            assert len(entries)==19
            for factor in (1, 3):
                token = f"4ring8pipelineILi{factor}EEE"
                (body, ops), = [(b, o) for k,b,o in entries if token in k]
                assert ops["ld.global.b8"]==4 and ops["st.global.b8"]==1
                assert ops["ld.const.b32"]==ops["bar.sync"]==ops["bar.warp.sync"]==1
                assert body.count("barrier.sync 1, 512;")==2 and body.count("barrier.sync 2, 512;")==1
            for role, stores in (("stage",12), ("recover",11), ("verify",0), ("refresh",11)):
                (body, ops), = [(b,o) for k,b,o in entries if "rotated_checkpoint" in k and role in k]
                assert ops["st.global.b32"]==stores and "ld.global" in body
                assert ops["st.global.b8"]==int(role in ("recover","refresh"))
                if role in ("verify","refresh"):
                    assert "atom." in body or "red." in body
            print(name, "worker, CUDA entries, dispatch, parity and boundary checks", len(entries))


def verify(attempt):
    import json
    from gfn_discovery_rotated_receipt import assess
    from mersenne_guarded_replay import RACE

    runner = gfn_t4.supervisor(Trial)
    folder = runner.latest(RACE/("cuda-"+Trial.name), attempt)
    ledger = json.loads((folder/"budget.json").read_bytes())
    receipt, = ledger["history"]
    assert receipt["zero_balance"] is True and ledger["metered"] == 0
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
    assert report["source"] == {k: sha256(v.encode()).hexdigest() for k,v in Trial.payload().items()}
    print("Attempt, report hash", attempt, receipt["report_sha256"])
    print("Build, trial, lease seconds, checks, estimated and billed CU",
          report["build_seconds"], report["trial_seconds"], receipt["released"]-receipt["started"],
          len(receipt["meter_checks"]), ledger["elapsed_estimate"], ledger["metered"])
    return assess(report["trial"])


def main():
    if not __debug__:
        raise RuntimeError("Enable source and trial checks")
    if "--remote" in sys.argv or sys.argv[1:] == ["--status"]:
        return gfn_t4.main(Trial, __doc__)
    cli = ArgumentParser(description=__doc__, allow_abbrev=False)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--run", metavar="MANIFEST")
    mode.add_argument("--verify", metavar="ATTEMPT")
    args = cli.parse_args()
    if args.verify:
        return verify(args.verify)
    from gfn_discovery_match_t4 import manifest
    from gfn_discovery_rotated_receipt import self_test

    data, _ = gfn_t4.package(gfn_t4.supervisor(Trial))
    digest = manifest(data)
    print("Source manifest", digest)
    preflight(data)
    self_test()
    if args.run:
        from gfn_inverse_t4 import run_free

        gfn_t4.require(args.run==digest, "source changed since preflight")
        Trial.payload = staticmethod(lambda: data)
        report = run_free(Trial)
        verify(report["attempt"])


if __name__ == "__main__":
    main()
