"""Compare two compact transposes against K on one mixed-power T4 trajectory."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from hashlib import sha256
import json
from pathlib import Path
import sys

import gfn_discovery_joint_t4 as joint
from gfn_discovery_joint_t4 import parent, skipped
import gfn_t4


DRIVER = Path(__file__).name
PARENT = joint.configuration(484)
SASS = "gfn_discovery_middle_nine_sass.py"
SHARED_SASS = "gfn_discovery_middle_reuse_sass.py"
ORDERS = ("KBN", "NBK", "KNB", "BNK", "NBK", "KBN", "BKN", "NKB")
STEMS = {"N": "minus", "B": "plain"}


def transform(control, source, stem):
    """Import the actual K bank type and keep only the standalone middle and its helpers."""
    from gfn_discovery_middle_nine import NINE
    from gfn_five_sources import _replace

    root = source.index("struct alignas(16) RootTwin")
    load = source.index("template<int Base, bool Back=false>")
    columns = source.index("template<bool Inverse>\n__global__ void __launch_bounds__(512,2) columns")
    tile = source.index("PAIR_INLINE int tile_offset", columns)
    end = source.index("\n#endif\n} // namespace detail", tile)
    assert source[:load] == control[:load]
    header = _replace(source[:root], "namespace folded_transform {", f"namespace {stem}_transform {{")
    header += """using folded_transform::RootTwin;
using folded_transform::Bank;
namespace detail {
using folded_transform::detail::unit_slot;
"""
    header += source[load:columns]+source[tile:end]
    header += "\n#endif\n} // namespace detail\n} // namespace "+stem+"_transform\n#undef PAIR_INLINE\n"
    assert header.count(NINE) == header.count("__global__") == 1
    assert header.count("__launch_bounds__(256,4) middle") == header.count("TileWord scratch[1024]") == 1
    return header


def integrate(data):
    """Reuse the validated mixed trial, its order, common addresses and independent oracle."""
    from gfn_discovery_match_t4 import isolate
    from gfn_discovery_middle_nine import variant
    from gfn_discovery_middle_reuse_t4 import Trial as Previous
    from gfn_discovery_parity_kernel import rounded, sources
    from gfn_five_sources import _replace

    assert Previous.identity["order"] == list(ORDERS)
    base = sources()
    control = data[skipped.KERNELS[skipped.TRANSFORM]]
    unit = _replace(data[parent.UNIT], Previous.success, Trial.success)
    for arm, stem in STEMS.items():
        mode = "skipped_negate" if arm == "N" else "skipped"
        layout = skipped.isolate(isolate(variant(base, mode)[rounded.LAYOUT]))
        header = f"gfn_{stem}_transform.cuh"
        data[header] = transform(control, layout, stem)
        body = data["gfn_skipped_segment.cuh"].replace("folded_segment", stem+"_segment")
        assert body.count("kernels::middle") == 2
        body = _replace(body, "verify(kernels::middle, 256, 3, 0)", "verify(kernels::middle, 256, 4, 0)")
        body = body.replace("kernels::middle", stem+"_transform::detail::middle")
        data[f"gfn_{stem}_segment.cuh"] = f'#include "{header}"\n'+body
        previous = Previous.identity["variants"][arm]+"_segment"
        assert unit.count(previous) == 3
        unit = unit.replace(previous, stem+"_segment")
    data[parent.UNIT] = unit
    data[gfn_t4.DRIVER] = _replace(data[gfn_t4.DRIVER],
        "from gfn_discovery_middle_reuse_sass import summarize",
        "from gfn_discovery_middle_nine_sass import summarize")


class Trial(PARENT):
    name = "gfn-discovery-middle-nine-484"
    identity = dict(calibration=name, multiplier=484, steps=6364, scored_steps=28512,
                    order=list(ORDERS), variants=STEMS)
    driver = DRIVER
    files = (*PARENT.files, DRIVER, SASS, SHARED_SASS,
             *(f"gfn_{stem}_{part}.cuh" for stem in STEMS.values() for part in ("transform", "segment")))
    window = 660
    success = "PASS COMPACT MIDDLE"

    @staticmethod
    def payload():
        from gfn_discovery_match_t4 import manifest
        from gfn_discovery_middle_reuse_native import MANIFEST
        from gfn_discovery_middle_reuse_t4 import Trial as Previous

        previous = Previous.payload()
        gfn_t4.require(manifest(previous) == MANIFEST, "three-arm parent source drift")
        data = {name: previous[name] for name in (*PARENT.files, SHARED_SASS)}
        integrate(data)
        data[DRIVER] = Path(__file__).read_text()
        data[SASS] = (gfn_t4.DIR/SASS).read_text()
        return data


def preflight(data):
    from subprocess import run
    from tempfile import TemporaryDirectory
    from gfn_discovery_match_preflight import DECLARATIONS
    from gfn_discovery_middle_nine_receipt import ORDERS as expected, SUCCESS, SYMBOLS, self_test
    from gfn_discovery_middle_nine_sass import SYMBOLS as names
    from gfn_discovery_middle_reference import check_header
    from gfn_discovery_shift_launch import CLANG, EXTRA, HOST, RUNTIME, SHUFFLE, STUB, WARP
    from gfn_dither_columns_ptx import kernel_bodies

    assert expected == ORDERS and SUCCESS == Trial.success
    assert SYMBOLS == {k: names[k] for k in STEMS}
    check_header(data[parent.HEADER])
    for arm, stem in STEMS.items():
        segment = data[f"gfn_{stem}_segment.cuh"]
        assert f"initialize('{arm}',{stem}_segment::resources" in data[parent.UNIT]
        assert f"verify({stem}_transform::detail::middle, 256, 4, 0)" in segment
        assert f"{stem}_transform::detail::middle<<<rows, 256>>>" in segment
        assert "cudaOccupancyMaxActiveBlocksPerMultiprocessor" in segment and "active < required" in segment
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, value in data.items():
            (folder/name).write_text(value)
        worker = f"""
from {Path(DRIVER).stem} import Trial
from {Path(SASS).stem} import summarize
assert Trial.files == {Trial.files!r}
assert Trial.identity == {Trial.identity!r}
assert Trial.window == 660 and Trial.driver == {DRIVER!r}
assert Trial.build('g++-13', True) == {Trial.build('g++-13', True)!r}
assert Trial.build('g++', False) == {Trial.build('g++', False)!r}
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
        assert len(kernels) == len({k for k, _, _ in kernels}) == 27
        for stem in ("parity", "folded"):
            for factor in (1, 3):
                prefix = f"_ZN11{stem}_ring8pipelineILi{factor}EEE"
                (body, ops), = [(b, o) for name, b, o in kernels if name.startswith(prefix)]
                assert ops["ld.global.b8"] == 4 and ops["st.global.b8"] == 1
                assert ops["ld.const.b32"] == ops["bar.sync"] == ops["bar.warp.sync"] == 1
                assert body.count("barrier.sync 1, 512;") == 2 and body.count("barrier.sync 2, 512;") == 1
        for arm, symbol in names.items():
            ops, = [o for name, _, o in kernels if name == symbol]
            assert ops["bar.sync"] == ops["bar.warp.sync"] == 2
            print(arm, "PTX instructions", ops.total())
        print("Worker, exponent, device entries and barriers passed", len(kernels))
    self_test()


def verify(attempt):
    from gfn_discovery_match_t4 import manifest
    from gfn_discovery_middle_nine_receipt import assess
    from gfn_discovery_middle_nine_sass import verify as verify_sass
    from gfn_discovery_middle_reference import check_header
    from gfn_discovery_resident_price import evaluate
    from mersenne_guarded_replay import RACE

    runner = gfn_t4.supervisor(Trial)
    folder = runner.latest(RACE/("cuda-"+Trial.name), attempt)
    ledger = json.loads((folder/"budget.json").read_bytes())
    receipt, = ledger["history"]
    assert receipt["zero_balance"] and ledger["metered"] == 0
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
    data = Trial.payload()
    assert report["source"] == {k: sha256(v.encode()).hexdigest() for k, v in data.items()}
    check_header((folder/"source"/parent.HEADER).read_text())
    print("Report hash, source manifest", receipt["report_sha256"], manifest(data))
    print("Build, trial, lease seconds, checks, estimated and billed CU",
          report["build_seconds"], report["trial_seconds"], receipt["released"]-receipt["started"],
          len(receipt["meter_checks"]), ledger["elapsed_estimate"], ledger["metered"])
    differences = verify_sass(report.get("middle", {}))
    print("Machine code differences", differences)
    eligible = []
    for arm, (timing, *prices) in assess(report).items():
        cost = evaluate(*prices)
        if timing and cost and not differences and report.get("sass_exit") == 0:
            eligible.append((prices[0], arm))
    print("For independent confirmation", sorted(eligible))


if __name__ == "__main__":
    if "--remote" in sys.argv or sys.argv[1:] == ["--status"]:
        gfn_t4.main(Trial, __doc__)
    else:
        from gfn_discovery_match_t4 import manifest

        gfn_t4.require(__debug__, "enable receipt and compiler checks")
        parser = ArgumentParser(description=__doc__, allow_abbrev=False)
        mode = parser.add_mutually_exclusive_group()
        mode.add_argument("--verify", nargs="?", const="", metavar="ATTEMPT")
        mode.add_argument("--run", metavar="MANIFEST")
        args = parser.parse_args()
        if args.verify is not None:
            verify(args.verify)
        else:
            payload, _ = gfn_t4.package(gfn_t4.supervisor(Trial))
            print("Source manifest", len(payload), manifest(payload))
            preflight(payload)
            if args.run:
                from gfn_inverse_t4 import run_free

                gfn_t4.require(args.run == manifest(payload), "payload drift since preflight")
                Trial.payload = staticmethod(lambda: payload)
                result = run_free(Trial)
                verify(result["attempt"])
