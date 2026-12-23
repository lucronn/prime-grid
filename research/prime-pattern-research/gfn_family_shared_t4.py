"""Stage, run or verify the public packed-verifier hardware trial."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from hashlib import sha256
import json
from pathlib import Path
from subprocess import run
import sys
from tempfile import TemporaryDirectory

import gfn_t4


DRIVER = Path(__file__).name
UNIT = "gfn_family_shared_device.cu"
BUILD = "gfn_family_shared_build.py"
FIXTURE = "gfn_family_shared_fixture.h"
PARAMS = ("gfn_discovery_ordinary_constants.h", "gfn_discovery_ordinary_weights.h", FIXTURE)
STATIC = (DRIVER, gfn_t4.DRIVER, BUILD, UNIT, "gfn_family_shared_backend.cuh",
          "gfn_family_shared_launch.cuh", "gfn_family_shared_rows.h", "gfn_rectangular_rows.h",
          "gfn_family_shared_oracle.cuh", "gfn_discovery_ordinary_ntt.cuh",
          "gfn_discovery_ordinary_carry.cuh", "gfn_discovery_ordinary_compare.h",
          "gfn_family_shared_compare.h", "gfn_warp_sensor.cuh")


def fixture(p):
    from gfn_discovery_ordinary import head, REPLAY
    from gfn_discovery_parity_schedule import exponent_head
    from gfn_dither_device import initializer
    from gfn_family_shared_steady import digits, LOCAL, WEIGHTED

    tail = {484: 1, 538: 27}[p.d]
    prefix = (exponent_head(p) if p.d == 484 else head(p))[:61]
    assert len(prefix) == 61 and prefix[0] == "1" and set(prefix) == {"0", "1"}
    low, high = digits(p.radix)
    residues = initializer(initializer((low%q, high%q, (low+1)%q)) for q in REPLAY)

    def words(value):
        cases = []
        for cut in (0, tail):
            x = value-((1 << cut)-1)
            assert 0 < x < 1 << 3456
            cases.append(initializer((x >> (32*i)) & 0xffffffff for i in range(108)))
        return initializer(cases)
    return f"""
namespace fixture {{
constexpr int zeros = {tail};
constexpr char head[] = "{prefix}";
constexpr unsigned digits[12][3] = {residues};
constexpr unsigned local[2][108] = {words(LOCAL)};
constexpr unsigned weighted[2][108] = {words(WEIGHTED)};
}}
"""


class Trial(gfn_t4.Trial):
    name = "gfn-family-shared-device"
    driver = DRIVER
    window = 360
    identity = dict(calibration=name, plans=[484, 538], entries=2097152, spans=4,
                    zeros=[1, 27], squares=3534, products=78, blocks=6, steps=32)
    files = (*STATIC, *PARAMS, "gfn_family_wide_transform.cuh", "gfn_family_wide_fields.h")
    success = "PASS SHARED DEVICE"

    @staticmethod
    def build(compiler, local_gmp):
        gfn_t4.require(compiler in gfn_t4.COMPILERS, "unknown CUDA host")
        return ["python3", "-B", BUILD, compiler, "local" if local_gmp else "stock"]

    @staticmethod
    def payload():
        import gfn_family_shared_backend as backend

        backend.bounds()
        data = {name: (gfn_t4.DIR/name).read_text() for name in STATIC}
        plans = backend.plan(), backend.ordinary.plan()
        assert (plans[0].d, plans[1].d) == (484, 538)
        data[backend.WORK] = backend.transform()
        data["gfn_family_wide_fields.h"] = backend.factors()
        for filename, generate in zip(PARAMS, (lambda p: backend.ordinary.constants(p=p),
                                              lambda p: backend.ordinary.carry_table(p.radix, from_witness=True),
                                              fixture), strict=True):
            data[filename] = ("#if WIDE_PLAN == 484\n"+generate(plans[0])+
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
import gfn_family_shared_build
from gfn_family_shared_t4 import Trial
assert Trial.files == {Trial.files!r}
assert Trial.identity == {Trial.identity!r}
assert Trial.build("g++-13", True) == {Trial.build("g++-13", True)!r}
assert Trial.build("g++", False) == {Trial.build("g++", False)!r}
"""
        run([sys.executable, "-B", "-E", "-S", "-c", worker], cwd=folder, check=True, timeout=10)
        (folder/"cuda_runtime.h").write_text(RUNTIME+HOST+EXTRA+"\nint cudaDeviceSynchronize();\n")
        for d in Trial.identity["plans"]:
            flags = [f"-DWIDE_PLAN={d}", "-isystem", "/opt/homebrew/include"]
            run([CLANG, "-std=c++17", "-I.", "-x", "cuda", "--cuda-gpu-arch=sm_75",
                 "-nocudainc", "-nocudalib", "-fsyntax-only", *flags, UNIT],
                cwd=folder, check=True, timeout=45)
            kernels = list(kernel_bodies(folder, f"#include <{UNIT}>\n", *flags))
            packed = [k for k in kernels if "shared_wide" in k[0] or "dither_transform" in k[0]]
            assert len(kernels) == len({k[0] for k in kernels}) == 13
            assert len(packed) == 5 and sorted(o["bar.sync"] for _, _, o in packed) == [1,4,4,8,12]
            assert not any(op.startswith(("div.", "rem.")) for _, _, ops in packed for op in ops)
            print("Plan, full CUDA entries, packed kernels", d, len(kernels), len(packed))


def verify(attempt):
    from gfn_discovery_match_t4 import manifest
    from gfn_family_shared_receipt import MANIFESTS, assess
    from mersenne_guarded_replay import RACE

    runner = gfn_t4.supervisor(Trial)
    folder = runner.latest(RACE/("cuda-"+Trial.name), attempt)
    ledger = json.loads((folder/"budget.json").read_bytes())
    receipt, = ledger["history"]
    assert receipt["zero_balance"] and ledger["metered"] == 0 and ledger["active"] is None
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
    data = {name: (folder/"source"/name).read_text() for name in Trial.files}
    assert manifest(data) in MANIFESTS
    assert report["source"] == {k: sha256(v.encode()).hexdigest() for k, v in data.items()}
    print("Report and source manifest", receipt["report_sha256"], manifest(data))
    print("Build, trial, lease seconds, checks, estimated and billed CU",
          report["build_seconds"], report["trial_seconds"], receipt["released"]-receipt["started"],
          len(receipt["meter_checks"]), ledger["elapsed_estimate"], ledger["metered"])
    return assess(report)


def main():
    if not __debug__:
        raise RuntimeError("Enable arithmetic and receipt checks")
    if "--remote" in sys.argv:
        return gfn_t4.main(Trial, __doc__)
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
        from gfn_family_shared_receipt import MANIFESTS, self_test
        from gfn_inverse_t4 import run_free
        self_test()
        gfn_t4.require(digest in MANIFESTS, "unregistered hardware trial")
        Trial.payload = staticmethod(lambda: data)
        report = run_free(Trial)
        return verify(report["attempt"])


if __name__ == "__main__":
    main()
