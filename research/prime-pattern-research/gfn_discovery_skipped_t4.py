"""Compare the original and skipped transforms on matched d=538 parity intervals."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import gfn_discovery_continuous_t4 as parent
import gfn_t4


DRIVER = Path(__file__).name
COMMON = "gfn_discovery_skipped_common.cuh"
TRANSFORM = "gfn_parity_pair_transform.cuh"
KERNELS = {
    TRANSFORM: "gfn_skipped_pair_transform.cuh",
    "gfn_discovery_direct_ring.cuh": "gfn_skipped_direct_ring.cuh",
    "gfn_aligned_octet_dispatch.cuh": "gfn_skipped_dispatch.cuh",
    "gfn_parity_ring_kernel.cuh": "gfn_skipped_ring_kernel.cuh",
    "gfn_discovery_parity_segment.cuh": "gfn_skipped_segment.cuh",
}


def isolate(source):
    for old, new in KERNELS.items():
        source = source.replace(old, new)
    for symbol in ("transform", "ring", "segment"):
        source = source.replace("parity_"+symbol, "folded_"+symbol)
    return source


def common(source):
    """Reuse the independent fork, snapshots, redraw and phase initialization."""
    from gfn_five_sources import _replace

    source = source[source.index('#include "gfn_discovery_match_prepare.cuh"'):source.index("void measure(")]
    source = _replace(source, "rounds = 6", "rounds = 8")
    source = _replace(source, "{0, 1, 1, 0, 0, 1}", "{0, 1, 0, 1, 1, 0, 1, 0}")
    source = _replace(source, "Snapshot endpoints[rounds][2];", "Snapshot endpoints[rounds][2][2];")
    source = _replace(source, "void match(", "bool identical(")
    source = _replace(source, 'require(!mismatch,"paired signed image or parity mismatch");',
                      'require(mismatch==0 || mismatch==3,"invalid parity or comparison flag");\n'
                      '        return mismatch==0;')
    return source+"} // namespace cadence\n"


class Trial(parent.Trial):
    name = "gfn-discovery-skipped-538"
    identity = {"calibration": name, "rounds": 8, "scored_steps": 49936}
    driver = DRIVER
    window = 960
    success = "PASS SKIPPED PARITY"
    files = (*parent.Trial.files, DRIVER, COMMON, *KERNELS.values())

    @staticmethod
    def payload():
        from gfn_discovery_centered_pair import transform
        from gfn_discovery_continuous_receipt import MANIFEST
        from gfn_discovery_match_t4 import isolate as standard, manifest
        from gfn_discovery_ordinary import plan
        from gfn_discovery_parity_kernel import sources, rounded
        from gfn_five_sources import _replace

        data = parent.Trial.payload()
        gfn_t4.require(manifest(data) == MANIFEST, "continuous parent source drift")
        layout = sources(plan())[rounded.LAYOUT]
        assert standard(layout) == data[TRANSFORM]
        for old, new in KERNELS.items():
            body = standard(transform(layout, "skipped")) if old == TRANSFORM else data[old]
            data[new] = isolate(body)
        data[DRIVER] = Path(__file__).read_text()
        data[COMMON] = common((gfn_t4.DIR/"gfn_discovery_cadence.cu").read_text())
        data[parent.UNIT] = Path(__file__).with_suffix(".cu").read_text()
        data[gfn_t4.DRIVER] = _replace(data[gfn_t4.DRIVER], "task.stderr[-16000:]", "task.stderr[-64000:]")
        return data


def preflight(data):
    from subprocess import run
    from tempfile import TemporaryDirectory
    from gfn_discovery_continuous_receipt import check_prefix
    from gfn_discovery_match_preflight import DECLARATIONS
    from gfn_discovery_shift_launch import CLANG, EXTRA, HOST, RUNTIME, SHUFFLE, STUB, WARP
    from gfn_dither_columns_ptx import kernel_bodies

    check_prefix(data[parent.HEADER])
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, body in data.items():
            (folder/name).write_text(body)
        worker = (f"from {Path(DRIVER).stem} import Trial\n"
                  f"assert Trial.files == {Trial.files!r}\n"
                  f"assert Trial.identity == {Trial.identity!r}\n"
                  f"assert Trial.build('g++-13', True) == {Trial.build('g++-13', True)!r}\n"
                  f"assert Trial.build('g++', False) == {Trial.build('g++', False)!r}\n")
        run([sys.executable, "-B", "-E", "-S", "-c", worker], cwd=folder, check=True, timeout=10)
        (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA+SHUFFLE+HOST+DECLARATIONS)
        (folder/"cooperative_groups.h").write_text(STUB)
        (folder/"sys").mkdir()
        (folder/"sys/random.h").write_text("#pragma once\n")
        flags = ["-isystem", "/opt/homebrew/include"]
        run([CLANG, "-std=c++17", "-I.", "-x", "cuda", "--cuda-gpu-arch=sm_75",
             "-nocudainc", "-nocudalib", "-fsyntax-only", *flags, parent.UNIT],
            cwd=folder, check=True, timeout=35)
        kernels = list(kernel_bodies(folder, f"#include <{parent.UNIT}>\n", *flags))
        assert len(kernels) == len({k for k, _, _ in kernels}) == 25
        for arm in ("parity", "folded"):
            for multiplier in (1, 3):
                symbol = f"_ZN11{arm}_ring8pipelineILi{multiplier}EEE"
                (body, ops), = [(body, ops) for name, body, ops in kernels if name.startswith(symbol)]
                assert ops["ld.global.b8"] == 4 and ops["st.global.b8"] == 1
                assert ops["ld.const.b32"] == ops["bar.sync"] == ops["bar.warp.sync"] == 1
                assert body.count("barrier.sync 1, 512;") == 2 and body.count("barrier.sync 2, 512;") == 1
                print(arm, multiplier, "PTX instructions", sum(ops.values()))
        print("Worker, prefix and device checks passed. Kernel count", len(kernels))


def main():
    if not __debug__:
        raise RuntimeError("enable trial assertions")
    if "--remote" in sys.argv or sys.argv[1:] == ["--status"]:
        return gfn_t4.main(Trial, __doc__)
    cli = ArgumentParser(description=__doc__, allow_abbrev=False)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--verify", metavar="ATTEMPT")
    mode.add_argument("--run", action="store_true")
    args = cli.parse_args()
    from gfn_discovery_match_t4 import manifest

    if args.verify:
        from gfn_discovery_skipped_receipt import verify
        return verify(args.verify)
    data, _ = gfn_t4.package(gfn_t4.supervisor(Trial))
    digest = manifest(data)
    print("Source manifest", len(data), digest)
    if args.run:
        from gfn_discovery_skipped_receipt import MANIFEST, verify
        from gfn_inverse_t4 import run_free

        gfn_t4.require(digest == MANIFEST, "unregistered skipped comparison")
        Trial.payload = staticmethod(lambda: data)
        report = run_free(Trial)
        return verify(report["attempt"])
    preflight(data)


if __name__ == "__main__":
    main()
