"""Compare K with the single-dot carry, including both scale conversions, on a free T4."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import gfn_discovery_joint_t4 as joint
from gfn_discovery_joint_t4 import parent, skipped
import gfn_t4


DRIVER = Path(__file__).name
CARRY = "gfn_even_carry.cuh"
PLAN = "gfn_even_plan.h"
EXIT = "gfn_even_exit.cuh"
SCALE = "gfn_even_scale.cuh"


def integrate(data, original):
    """Both variants use K's transform, field order, draw tables and launch lengths."""
    import gfn_discovery_even_one as one
    import gfn_discovery_parity_kernel as parity
    from gfn_discovery_even_scale import header
    from gfn_five_sources import _replace

    layout = data[skipped.KERNELS[skipped.TRANSFORM]]
    data[skipped.TRANSFORM] = layout.replace("folded_transform", "parity_transform")
    assert skipped.isolate(data[skipped.TRANSFORM]) == layout
    assert data[parity.kernel.CARRY] == parity.carry()
    assert data[parity.kernel.PLAN] == "".join(parity.parameters(original, a) for a in (1, 3))

    trial = one.one_plan(original, bits=15)
    data[SCALE] = header(original)
    data[PLAN] = "".join(one.parameters(trial, a) for a in (1, 3))
    data[CARRY] = _replace(one.carry(bits=15), parity.kernel.PLAN, PLAN).replace(
        "namespace direct", "namespace short_carry")
    # The standalone exit consumes the same projection as the cooperative loop.
    def private_carry(source):
        return _replace(source, parity.kernel.CARRY, CARRY).replace("direct::", "short_carry::")

    ring = skipped.KERNELS[parity.kernel.RING]
    segment = skipped.KERNELS["gfn_discovery_parity_segment.cuh"]
    data[ring] = private_carry(data[ring])
    data[EXIT] = private_carry(data[parity.EXIT]).replace("direct_exit", "folded_exit")
    data[segment] = _replace(data[segment], parity.EXIT, EXIT).replace("direct_exit", "folded_exit")
    assert "direct::" not in data[ring]+data[EXIT] and "direct_exit" not in data[segment]

    # Time the control resources and root-bank upload in the same way as B.
    common = data[skipped.COMMON]
    include = '#include "gfn_discovery_continuous_boundary.cuh"\n'
    data[skipped.COMMON] = include+_replace(common, include, "")
    prepare = data[parent.PREPARE]
    start = prepare.index("    parity_segment::resources();")
    report = prepare.index("    for (int a : {1,3})", start)
    roots = prepare.index("    roots = allocate<Bank>", report)
    end = prepare.index("    work = allocate<U>", roots)
    setup = prepare[start:report]+prepare[roots:end]
    data[parent.PREPARE] = (prepare[:start]+"    const double setup = publication::elapsed([&] {\n"
                            +setup+"    });\n"+prepare[report:roots]
                            +'    std::printf("SETUP K %.6f\\n",setup);\n'+prepare[end:])
    data[parent.UNIT] = Path(__file__).with_suffix(".cu").read_text()
    data[DRIVER] = Path(__file__).read_text()


def configuration(d):
    base = joint.configuration(d)

    class Trial(base):
        name = f"gfn-discovery-even-{d}"
        identity = dict(calibration=name, multiplier=d, rounds=8, scored_steps=49936, bits=15)
        driver = DRIVER
        files = (*base.files, DRIVER, CARRY, PLAN, EXIT, SCALE)
        success = "PASS EVEN CARRY"

        @staticmethod
        def payload():
            from gfn_discovery_joint_receipt import MANIFESTS
            from gfn_discovery_match_t4 import manifest
            import gfn_discovery_ordinary as ordinary
            import gfn_discovery_parity_kernel as parity

            data = base.payload()
            gfn_t4.require(manifest(data) == MANIFESTS[d], "joint control source drift")
            integrate(data, parity.plan() if d == 484 else ordinary.plan())
            return data

    return Trial


def preflight(trial, data):
    from subprocess import run
    from tempfile import TemporaryDirectory
    from gfn_discovery_even_launch import check
    from gfn_discovery_joint_receipt import check_header
    from gfn_discovery_match_preflight import DECLARATIONS
    from gfn_discovery_shift_launch import CLANG, EXTRA, HOST, RUNTIME, SHUFFLE, STUB, WARP
    from gfn_dither_columns_ptx import kernel_bodies

    check_header(trial, data[parent.HEADER])
    check(data)
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, body in data.items():
            (folder/name).write_text(body)
        worker = f"""
from gfn_discovery_joint_case import MULTIPLIER
from gfn_discovery_even_t4 import configuration
trial = configuration(MULTIPLIER)
assert trial.files == {trial.files!r} and trial.identity == {trial.identity!r}
assert trial.driver == {DRIVER!r} and trial.window == 840
assert trial.build('g++-13', True) == {trial.build('g++-13', True)!r}
assert trial.build('g++', False) == {trial.build('g++', False)!r}
"""
        run([sys.executable, "-B", "-E", "-S", "-c", worker], cwd=folder, check=True, timeout=20)
        (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA+SHUFFLE+HOST+DECLARATIONS)
        (folder/"cooperative_groups.h").write_text(STUB)
        (folder/"sys").mkdir()
        (folder/"sys/random.h").write_text("#pragma once\n")
        flags = ["-isystem", "/opt/homebrew/include"]
        run([CLANG, "-std=c++17", "-I.", "-x", "cuda", "--cuda-gpu-arch=sm_75",
             "-nocudainc", "-nocudalib", "-fsyntax-only", *flags, parent.UNIT],
            cwd=folder, check=True, timeout=45)
        kernels = list(kernel_bodies(folder, f"#include <{parent.UNIT}>\n", *flags))
        assert len(kernels) == len({k for k, _, _ in kernels}) == 29
        for stem, exit_name in (("parity", "direct"), ("folded", "folded")):
            for a in (1, 3):
                pipeline = f"_ZN11{stem}_ring8pipelineILi{a}EEE"
                exit_kernel = f"_ZN11{exit_name}_exit5carryILi{a}EEE"
                (body, ops), = [(b, o) for k, b, o in kernels if k.startswith(pipeline)]
                (end,) = [o for k, _, o in kernels if k.startswith(exit_kernel)]
                assert ops["ld.global.b8"] == 4 and ops["st.global.b8"] == 1
                assert ops["ld.const.b32"] == ops["bar.sync"] == ops["bar.warp.sync"] == 1
                assert body.count("barrier.sync 1, 512;") == 2 and body.count("barrier.sync 2, 512;") == 1
                assert end["ld.global.b8"] == end["bar.sync"] == 2 and end["st.global.b8"] == 1
                print(stem, a, "pipeline and exit PTX instructions", ops.total(), end.total())
        conversions = [k for k, _, _ in kernels if k.startswith("_ZN10even_scale7convert")]
        assert len(conversions) == 2
        print("Worker, independent prefix and PTX paths passed", len(kernels), conversions)


def verify(trial, attempt, digest):
    from gfn_discovery_even_receipt import assess
    from gfn_discovery_joint_receipt import load_report

    return load_report(trial, attempt, expected_manifest=digest, parser=assess)


def main():
    gfn_t4.require(__debug__, "enable arithmetic and timing checks")
    if "--remote" in sys.argv:
        from gfn_discovery_joint_case import MULTIPLIER
        return gfn_t4.main(configuration(MULTIPLIER), __doc__)
    if sys.argv[1:] == ["--status"]:
        return gfn_t4.main(configuration(484), __doc__)
    cli = ArgumentParser(description=__doc__, allow_abbrev=False)
    cli.add_argument("d", type=int, choices=(484, 538))
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--run", metavar="MANIFEST")
    mode.add_argument("--verify", metavar="ATTEMPT")
    args = cli.parse_args()
    from gfn_discovery_even_receipt import self_test
    from gfn_discovery_match_t4 import manifest

    trial = configuration(args.d)
    data, _ = gfn_t4.package(gfn_t4.supervisor(trial))
    digest = manifest(data)
    print("Manifest", digest)
    self_test(configuration)
    if args.verify:
        return verify(trial, args.verify, digest)
    preflight(trial, data)
    if args.run:
        from gfn_inverse_t4 import run_free

        gfn_t4.require(digest == args.run, "source changed since preflight")
        trial.payload = staticmethod(lambda: data)
        report = run_free(trial)
        verify(trial, report["attempt"], digest)


if __name__ == "__main__":
    main()
