"""Supervise a connected d=484 power with the two signed transforms and K."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from pathlib import Path
import sys

import gfn_discovery_joint_t4 as joint
from gfn_discovery_joint_t4 import parent, skipped
import gfn_t4


DRIVER = Path(__file__).name
PARENT = joint.configuration(484)
MODES = {"middle": "middle", "signed": "exact"}


def rename(filename, stem):
    return filename.replace("gfn_skipped_", f"gfn_{stem}_")


def add_engines(data):
    """Pin K in its timed namespace, then vary only the transform."""
    from gfn_discovery_match_t4 import isolate
    from gfn_discovery_parity_kernel import plan, rounded, sources
    from gfn_discovery_signed_branch import variant

    original = sources(plan())
    field = rounded.LAYOUT
    transform = skipped.KERNELS[skipped.TRANSFORM]

    def layout(mode):
        changed = variant(original, mode)
        assert changed.keys() == original.keys()
        assert {k for k in original if changed[k]!=original[k]} == {field}
        return skipped.isolate(isolate(changed[field]))

    assert layout("skipped") == data[transform]
    for stem, mode in MODES.items():
        for filename in skipped.KERNELS.values():
            body = layout(mode) if filename == transform else data[filename]
            dest = rename(filename, stem)
            assert dest not in data
            for old in skipped.KERNELS.values():
                body = body.replace(old, rename(old, stem))
            for name in ("transform", "ring", "segment"):
                body = body.replace("folded_"+name, stem+"_"+name)
            if filename == "gfn_skipped_dispatch.cuh":
                # A duplicate 24,320-byte table per arm exceeds T4 constant
                # memory. Both new engines consume K's identical schedule.
                start = body.index("#if defined(__CUDACC__)")
                end = body.index("static_assert(sizeof(dispatch_words)==24320);")
                assert body[start:end].count('#include "gfn_aligned_octet_dispatch.inc"') == 1
                body = body[:start]+"""#if defined(__CUDACC__) || defined(__CUDA__)
#define OCTET_INLINE __device__ __forceinline__
#else
#define OCTET_INLINE inline
#endif
using folded_ring::dispatch_words;
"""+body[end:]
            data[dest] = body


class Trial(PARENT):
    name = "gfn-discovery-signed-middle-484"
    identity = dict(calibration=name, multiplier=484, steps=6364, scored_steps=28512,
                    order=["KEM","MEK","KME","EMK","MEK","KEM","EKM","MKE"])
    driver = DRIVER
    files = (*PARENT.files, DRIVER,
             *(rename(f, stem) for stem in MODES for f in skipped.KERNELS.values()))
    window = 660
    success = "PASS SIGNED MIDDLE"

    @staticmethod
    def payload():
        from gfn_discovery_joint_receipt import MANIFESTS
        from gfn_discovery_match_t4 import manifest
        from gfn_discovery_middle_reference import adapt

        data = PARENT.payload()
        gfn_t4.require(manifest(data)==MANIFESTS[484], "joint parent source drift")
        adapt(data)
        add_engines(data)
        # Keep the common snapshot and clock, dropping the old trial and its
        # independent plain-phase branch. Ordinary images now form one chain.
        common = data[skipped.COMMON]
        snapshot = common[:common.index("struct Experiment {")]
        clock = common[common.index("namespace cadence {"):common.index("void prepare()")]
        data[skipped.COMMON] = snapshot+"} // namespace\n\n"+clock+"} // namespace cadence\n"
        data[parent.UNIT] = (gfn_t4.DIR/"gfn_discovery_signed_middle.cu").read_text()
        data[DRIVER] = Path(__file__).read_text()
        return data


def preflight(data):
    from subprocess import run
    from tempfile import TemporaryDirectory
    from gfn_discovery_match_preflight import DECLARATIONS
    from gfn_discovery_middle_reference import check_header
    from gfn_discovery_shift_launch import CLANG, EXTRA, HOST, RUNTIME, SHUFFLE, STUB, WARP
    from gfn_dither_columns_ptx import kernel_bodies

    check_header(data[parent.HEADER])
    tables = sum(body.count("static __constant__ U dispatch_words[")
                 for name, body in data.items() if name.endswith(".cuh"))
    assert tables == 2
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, body in data.items():
            (folder/name).write_text(body)
        worker = f"""
from {Path(DRIVER).stem} import Trial
assert Trial.files == {Trial.files!r}
assert Trial.identity == {Trial.identity!r}
assert Trial.window == 660 and Trial.driver == {DRIVER!r}
assert Trial.build('g++-13', True) == {Trial.build('g++-13', True)!r}
assert Trial.build('g++', False) == {Trial.build('g++', False)!r}
"""
        run([sys.executable, "-B", "-E", "-S", "-c", worker], cwd=folder, check=True, timeout=20)
        # Clang's header-free pass needs the CUDA intrinsic. The worker
        # builds against the native runtime and uses its own implementation.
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
             "-nocudainc", "-nocudalib", "-fsyntax-only", *flags, parent.UNIT],
            cwd=folder, check=True, timeout=45)
        kernels = list(kernel_bodies(folder, f"#include <{parent.UNIT}>\n", *flags))
        assert len(kernels)==len({k for k, _, _ in kernels})==35
        for stem in ("parity", "folded", *MODES):
            for factor in (1, 3):
                symbol = f"_ZN11{stem}_ring8pipelineILi{factor}EEE"
                (body, ops), = [(b, o) for name, b, o in kernels if name.startswith(symbol)]
                assert ops["ld.global.b8"]==4 and ops["st.global.b8"]==1
                assert ops["ld.const.b32"]==ops["bar.sync"]==ops["bar.warp.sync"]==1
                if stem in MODES:
                    assert "folded_ring" in body and "dispatch_words" in body
                assert body.count("barrier.sync 1, 512;")==2 and body.count("barrier.sync 2, 512;")==1
                print(stem, factor, "PTX instructions", sum(ops.values()))
        print("Worker, exponent, device entries and barriers passed", len(kernels))


def verify(attempt):
    from hashlib import sha256
    import json
    from gfn_discovery_match_t4 import manifest
    from gfn_discovery_middle_reference import check_header
    from gfn_discovery_signed_middle_price import evaluate
    from gfn_discovery_signed_middle_receipt import assess
    from mersenne_guarded_replay import RACE

    runner = gfn_t4.supervisor(Trial)
    folder = runner.latest(RACE/("cuda-"+Trial.name), attempt)
    ledger = json.loads((folder/"budget.json").read_bytes())
    receipt, = ledger["history"]
    assert receipt["zero_balance"] is True and ledger["metered"] == 0
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
    data = Trial.payload()
    assert report["source"] == {k: sha256(v.encode()).hexdigest() for k,v in data.items()}
    check_header((folder/"source"/parent.HEADER).read_text())
    print("Attempt, digest, source manifest", attempt, receipt["report_sha256"], manifest(data))
    print("Build, trial, lease seconds, checks, estimated and billed CU",
          report["build_seconds"], report["trial_seconds"], receipt["released"]-receipt["started"],
          len(receipt["meter_checks"]), ledger["elapsed_estimate"], ledger["metered"])
    for arm, (timing, *prices) in assess(report).items():
        cost = evaluate(*prices)
        print("Confirm separately", arm, timing and cost, "Timing and cost", timing, cost)


def main():
    gfn_t4.require(__debug__, "enable trial assertions")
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
    from gfn_discovery_signed_middle_receipt import self_test

    data, _ = gfn_t4.package(gfn_t4.supervisor(Trial))
    digest = manifest(data)
    print("Source manifest", len(data), digest)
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
