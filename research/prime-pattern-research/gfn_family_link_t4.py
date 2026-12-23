"""Preflight, measure or verify two public compact export and equality fixtures."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
import json
from pathlib import Path
import re
from subprocess import run
import sys
from tempfile import TemporaryDirectory

import gfn_t4
from gfn_t4 import require

DRIVER = Path(__file__).name
UNIT = "gfn_family_link_device.cu"
STATIC = (DRIVER, gfn_t4.DRIVER, UNIT, "gfn_family_link.cuh", "gfn_family_shared_compare.h",
          "gfn_discovery_ordinary_compare.h", "gfn_warp_sensor.cuh")
CONSTANTS = "gfn_discovery_ordinary_constants.h"
TABLES = "gfn_family_link_tables.h"
PLANS = (484, 538)


def build(compiler, source):
    """Build each plan in a separate binary, preserving both assembler listings."""
    require(compiler in gfn_t4.COMPILERS and source in ("stock", "local"), "invalid toolchain")
    includes, libraries = [], ["-lgmpxx", "-lgmp"]
    if source == "local":
        includes = ["-Iusr/include", "-Iusr/include/x86_64-linux-gnu"]
        libraries = ["usr/lib/x86_64-linux-gnu/libgmpxx.a", "usr/lib/x86_64-linux-gnu/libgmp.a"]
    for d in PLANS:
        cmd = ["nvcc", "-ccbin", compiler, "-std=c++17", "-O3", "-arch=sm_75",
               "-Xptxas=-v", f"-DWIDE_PLAN={d}", *includes, "-o", f"link{d}",
               UNIT, *libraries, "-ldl"]
        result = run(cmd, capture_output=True, text=True, timeout=65)
        if result.returncode:
            print(result.stdout[-2000:], result.stderr[-10000:], file=sys.stderr)
            raise RuntimeError("CUDA compilation failed")
        print("COMPILED", d)
        print(result.stderr.rstrip())
        require(len(re.findall(r"Function properties for (\w+)", result.stderr)) >= 2,
                "missing assembler log")
    check = Path("check")
    check.write_text(f"""#!/usr/bin/env python3
import subprocess
for d in {PLANS!r}:
    subprocess.run([f"./link{{d}}"], check=True)
print("PASS FAMILY LINK")
""")
    check.chmod(0o700)


class Trial(gfn_t4.Trial):
    name = "gfn-family-link"
    driver = DRIVER
    window = 270
    identity = dict(calibration=name, plans=list(PLANS), entries=2097152, rounds=8, calls=8)
    files = (*STATIC, CONSTANTS, TABLES)
    success = "PASS FAMILY LINK"

    @staticmethod
    def build(compiler, local_gmp):
        require(compiler in gfn_t4.COMPILERS and type(local_gmp) is bool, "invalid CUDA host")
        return ["python3", "-B", DRIVER, "--build-link", compiler, "local" if local_gmp else "stock"]

    @staticmethod
    def payload():
        import gfn_family_link as link

        backend = link.backend
        plans = backend.plan(), backend.ordinary.plan()
        assert tuple(p.d for p in plans) == PLANS
        assert (backend.CONSTANTS, link.TABLE, link.HEADER) == (CONSTANTS, TABLES, STATIC[3])
        data = {name: (gfn_t4.DIR/name).read_text() for name in STATIC}
        for header, generate in ((CONSTANTS, lambda p: backend.ordinary.constants(p=p)),
                                 (TABLES, link.tables)):
            data[header] = ("#if WIDE_PLAN == 484\n"+generate(plans[0])+
                            "\n#elif WIDE_PLAN == 538\n"+generate(plans[1])+
                            '\n#else\n#error "missing public plan"\n#endif\n')
        return data


def preflight(data):
    from gfn_discovery_shift_launch import CLANG, RUNTIME, HOST, EXTRA
    from gfn_dither_columns_ptx import kernel_bodies

    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, body in data.items():
            (folder/name).write_text(body)
        worker = f"""
from gfn_family_link_t4 import Trial
assert Trial.files == {Trial.files!r}
assert Trial.identity == {Trial.identity!r}
assert Trial.build("g++-13", True) == {Trial.build("g++-13", True)!r}
assert Trial.build("g++", False) == {Trial.build("g++", False)!r}
"""
        run([sys.executable, "-B", "-E", "-S", "-c", worker], cwd=folder, check=True, timeout=15)
        (folder/"cuda_runtime.h").write_text(RUNTIME+HOST+EXTRA+"\nint cudaDeviceSynchronize();\n")
        for d in PLANS:
            flags = [f"-DWIDE_PLAN={d}", "-isystem", "/opt/homebrew/include"]
            run([CLANG, "-std=c++17", "-I.", "-x", "cuda", "--cuda-gpu-arch=sm_75",
                 "-nocudainc", "-nocudalib", "-fsyntax-only", *flags, UNIT],
                cwd=folder, check=True, timeout=45)
            kernels = list(kernel_bodies(folder, f"#include <{UNIT}>\n", *flags))
            assert len(kernels) == 2
            for name in ("convert", "compare"):
                ops, = [counts for symbol, _, counts in kernels if f"11family_link14{name}_kernel" in symbol]
                assert ops["bar.sync"] == 1 and not any(k.startswith(("div.", "rem.")) for k in ops)
                print("Plan, kernel, PTX instruction count", d, name, sum(ops.values()))


def verify(attempt):
    from gfn_discovery_match_t4 import manifest
    from gfn_family_link import MANIFEST
    from gfn_family_link_receipt import assess
    from mersenne_guarded_replay import RACE

    runner = gfn_t4.supervisor(Trial)
    folder = runner.latest(RACE/("cuda-"+Trial.name), attempt)
    budget = json.loads((folder/"budget.json").read_bytes())
    receipt, = budget["history"]
    require(receipt["zero_balance"] is True and budget["active"] is None and budget["metered"] == 0,
            "unresolved or metered hardware trial")
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
    data = {name: (folder/"source"/name).read_text() for name in Trial.files}
    require(manifest(data) == MANIFEST, "unexpected link sources")
    print("Attempt, report and source manifest", folder.name, receipt["report_sha256"], MANIFEST)
    print("Build, trial, lease seconds, checks, estimated and billed CU", report["build_seconds"],
          report["trial_seconds"], receipt["released"]-receipt["started"],
          len(receipt["meter_checks"]), budget["elapsed_estimate"], budget["metered"])
    return assess(report)


def measure(data, digest):
    from gfn_family_link import MANIFEST
    from gfn_family_link_receipt import self_test
    from gfn_family_link_price import archived
    from gfn_inverse_t4 import run_free
    from mersenne_guarded_replay import RACE

    require(digest == MANIFEST, "unregistered link sources")
    self_test()
    archived()
    base = RACE/("cuda-"+Trial.name)
    for path in base.glob("*/report.json"):
        prior = json.loads(path.read_bytes())
        require(prior.get("trial_exit") != 0, "successful trial already exists, use --verify")
    Trial.payload = staticmethod(lambda: data)
    result = run_free(Trial)
    return verify(result["attempt"])


def main():
    require(__debug__, "Enable arithmetic and receipt checks")
    if "--remote" in sys.argv:
        return gfn_t4.main(Trial, __doc__)
    if sys.argv[1:2] == ["--build-link"]:
        return build(*sys.argv[2:])
    parser = ArgumentParser(description=__doc__, allow_abbrev=False)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--run", action="store_true")
    mode.add_argument("--status", action="store_true")
    mode.add_argument("--verify", metavar="ATTEMPT")
    args = parser.parse_args()
    if args.status:
        return gfn_t4.main(Trial, __doc__)
    if args.verify:
        return verify(args.verify)
    from gfn_discovery_match_t4 import manifest

    data, _ = gfn_t4.package(gfn_t4.supervisor(Trial))
    digest = manifest(data)
    print("Files, manifest", len(data), digest)
    preflight(data)
    if args.run:
        return measure(data, digest)


if __name__ == "__main__":
    main()
