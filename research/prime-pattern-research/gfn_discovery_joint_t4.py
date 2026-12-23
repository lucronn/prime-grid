"""Test skipped arithmetic with one protected call against the original 48 calls."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import gfn_discovery_skipped_t4 as skipped
from gfn_discovery_skipped_t4 import parent
import gfn_t4


DRIVER = Path(__file__).name
CASE = "gfn_discovery_joint_case.py"


def joint_unit(source):
    from gfn_five_sources import _replace

    source = _replace(source, '#include "gfn_skipped_segment.cuh"',
                      '#include "gfn_skipped_segment.cuh"\n#include <type_traits>')
    short = """        for (int slice=0; slice<47; ++slice)
            advance(live,factors+slice*width,width,true);
        advance(live,factors+47*width,33,true);"""
    source = _replace(source, short, """        if constexpr (std::is_same_v<Engine,folded_segment::Buffers>) {
            folded_segment::advance(live,factors,counts[phase],true);
        } else {
            static_assert(std::is_same_v<Engine,parity_segment::Buffers>);
            for (int slice=0; slice<47; ++slice)
                parity_segment::advance(live,factors+slice*width,width,true);
            parity_segment::advance(live,factors+47*width,33,true);
        }""")
    # Verify both live and restored images on the device. Only after exact
    # equality can we count one complete GMP check for both copies.
    begin = source.index("            const bool same = pair[0]")
    end = source.index("\n        }\n    }\n    trial.reset();", begin)
    source = source[:begin]+r"""            const auto& cold = trial->cold[r][p];
            require(pair[0].identical(pair[1].image,pair[1].bits),"live pair disagreement");
            require(cold[0].identical(cold[1].image,cold[1].bits),"cold pair disagreement");
            ordinary_check::compare_image(pair[0].image,pair[0].bits,expected);
            ordinary_check::compare_image(cold[0].image,cold[0].bits,expected);
            std::printf("PAIRED LIVE COLD %d %d %d %d\n",r,p,words,length);"""+source[end:]
    source = _replace(source, 'std::puts("PASS SKIPPED PARITY")', 'std::puts("PASS JOINT PARITY")')
    return _replace(source, "    cadence::prepare();",
                    '    std::printf("JOINT %d S 48 K 1\\n",ref::multiplier);\n    cadence::prepare();')


def configuration(d):
    if d not in (538, 484):
        raise ValueError("unknown trial multiplier")

    class Trial(skipped.Trial):
        name = f"gfn-discovery-joint-{d}"
        identity = dict(skipped.Trial.identity, calibration=name, multiplier=d, calls=[48, 1])
        driver = DRIVER
        window = 840
        success = "PASS JOINT PARITY"
        files = (*skipped.Trial.files, DRIVER, CASE)

        @staticmethod
        def payload():
            from gfn_discovery_match_t4 import manifest
            from gfn_discovery_skipped_receipt import MANIFEST

            data = skipped.Trial.payload()
            gfn_t4.require(manifest(data)==MANIFEST, "skipped parent source drift")
            if d==484:
                from gfn_discovery_joint_reference import adapt
                adapt(data)
            data[DRIVER] = Path(__file__).read_text()
            data[CASE] = f"MULTIPLIER = {d}\n"
            data[parent.UNIT] = joint_unit(data[parent.UNIT])
            return data

    return Trial


def preflight(trial, data):
    from subprocess import run
    from tempfile import TemporaryDirectory
    from gfn_discovery_match_preflight import DECLARATIONS
    from gfn_discovery_shift_launch import CLANG, EXTRA, HOST, RUNTIME, SHUFFLE, STUB, WARP
    from gfn_dither_columns_ptx import kernel_bodies
    from gfn_discovery_joint_receipt import check_header

    check_header(trial, data[parent.HEADER])
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, body in data.items():
            (folder/name).write_text(body)
        worker = f"""
from gfn_discovery_joint_case import MULTIPLIER
from gfn_discovery_joint_t4 import configuration
trial = configuration(MULTIPLIER)
assert trial.files == {trial.files!r}
assert trial.identity == {trial.identity!r}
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
        assert len(kernels)==len({k for k, _, _ in kernels})==25
        for arm in ("parity", "folded"):
            for factor in (1, 3):
                symbol = f"_ZN11{arm}_ring8pipelineILi{factor}EEE"
                (body, ops), = [(b, o) for name, b, o in kernels if name.startswith(symbol)]
                assert ops["ld.global.b8"]==4 and ops["st.global.b8"]==1
                assert ops["ld.const.b32"]==ops["bar.sync"]==ops["bar.warp.sync"]==1
                assert body.count("barrier.sync 1, 512;")==2 and body.count("barrier.sync 2, 512;")==1
                print(arm, factor, "PTX instructions", sum(ops.values()))
        print("Worker and prefix passed. Kernels", len(kernels))


def main():
    gfn_t4.require(__debug__, "enable trial assertions")
    if "--remote" in sys.argv:
        from gfn_discovery_joint_case import MULTIPLIER
        return gfn_t4.main(configuration(MULTIPLIER), __doc__)
    if sys.argv[1:] == ["--status"]:
        return gfn_t4.main(configuration(538), __doc__)
    cli = ArgumentParser(description=__doc__, allow_abbrev=False)
    cli.add_argument("d", type=int, choices=(538, 484))
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--verify", metavar="ATTEMPT")
    mode.add_argument("--run", action="store_true")
    args = cli.parse_args()
    from gfn_discovery_joint_receipt import MANIFESTS, verify
    from gfn_discovery_match_t4 import manifest

    trial = configuration(args.d)
    if args.verify:
        return verify(trial, args.verify)
    data, _ = gfn_t4.package(gfn_t4.supervisor(trial))
    digest = manifest(data)
    print("Source manifest", len(data), digest)
    if args.run:
        from gfn_inverse_t4 import run_free

        gfn_t4.require(digest == MANIFESTS.get(args.d), "unregistered combined trial")
        trial.payload = staticmethod(lambda: data)
        report = run_free(trial)
        return verify(trial, report["attempt"])
    preflight(trial, data)


if __name__ == "__main__":
    main()
