"""Connect four mixed intervals on two independent K and b=15 trajectories."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from pathlib import Path
import sys

import gfn_discovery_even_t4 as pilot
from gfn_discovery_joint_t4 import parent, skipped
import gfn_t4


DRIVER = Path(__file__).name
SETUP = "gfn_even_connected_setup.cuh"
BASE = pilot.configuration(484)
ORDERS = ("KB", "BK", "KB", "BK", "BK", "KB", "KB", "BK")


def helpers(unit):
    """Keep the pilot's measured device calls and the signed trial's separate oracle."""
    from gfn_five_sources import _replace

    warm = unit[unit.index("template<bool Forward>"):unit.index("template<bool Short, class Engine>")]
    signed = (gfn_t4.DIR/"gfn_discovery_signed_middle.cu").read_text()
    reference = signed[signed.index("struct Reference {"):signed.index("template<class T, class Kernel>")]
    timed = unit[unit.index("    parity_segment::Event first"):unit.index('    std::printf("TIMED')]
    timed = _replace(timed, "trial->factors[phase],counts[phase]", "factors,mixed")
    return warm+reference+"""template<bool Short, class Engine>
void time_interval(int r, Engine& live, const U* factors) {
"""+timed+r"""    std::printf("TIMED %d %c %.6f %.6f %.6f\n",r,Short ? 'B' : 'K',
                double(gpu),after-before,(before+after)/2);
    if constexpr (Short)
        std::printf("SCALE %d %.6f %.6f\n",r,
                    double(duration(first,entered)),double(duration(leaving,last)));
}
"""


class Trial(BASE):
    name = "gfn-discovery-even-connected-484"
    identity = dict(calibration=name, multiplier=484, steps=6364, scored_steps=19008,
                    order=list(ORDERS), paths=2, bits=15)
    driver = DRIVER
    files = (*BASE.files, DRIVER, SETUP)
    window = 660
    success = "PASS EVEN CONNECTED"

    @staticmethod
    def payload():
        from gfn_discovery_even_price import MANIFESTS
        from gfn_discovery_match_t4 import manifest
        from gfn_discovery_middle_reference import adapt

        data = BASE.payload()
        gfn_t4.require(manifest(data) == MANIFESTS[484], "single-dot parent drift")
        adapt(data)
        common = data[skipped.COMMON]
        snapshot = common[:common.index("struct Experiment {")]
        clock = common[common.index("namespace cadence {"):common.index("void prepare()")]
        data[skipped.COMMON] = snapshot+"} // namespace\n\n"+clock+"} // namespace cadence\n"
        data[SETUP] = helpers(data[parent.UNIT])
        data[parent.UNIT] = Path(__file__).with_suffix(".cu").read_text()
        data[DRIVER] = Path(__file__).read_text()
        return data


def preflight(data):
    from subprocess import run
    from tempfile import TemporaryDirectory
    from gfn_discovery_even_connected_launch import check
    from gfn_discovery_match_preflight import DECLARATIONS
    from gfn_discovery_middle_reference import check_header
    from gfn_discovery_shift_launch import CLANG, EXTRA, HOST, RUNTIME, SHUFFLE, STUB, WARP
    from gfn_dither_columns_ptx import kernel_bodies

    check_header(data[parent.HEADER])
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, source in data.items():
            (folder/name).write_text(source)
        worker = f"""
from {Path(DRIVER).stem} import Trial
assert Trial.files == {Trial.files!r} and Trial.identity == {Trial.identity!r}
assert Trial.window == 660 and Trial.driver == {DRIVER!r}
assert Trial.build("g++-13",True) == {Trial.build("g++-13", True)!r}
assert Trial.build("g++",False) == {Trial.build("g++", False)!r}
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
        assert sum(k.startswith("_ZN10even_scale7convert") for k, _, _ in kernels) == 2
        print("Worker, independent directed prefix, PTX entries", len(kernels))
        check(data, folder)


def verify(attempt, source):
    from hashlib import sha256
    import json
    from gfn_discovery_even_connected_receipt import assess
    from gfn_discovery_middle_reference import check_header
    from mersenne_guarded_replay import RACE

    runner = gfn_t4.supervisor(Trial)
    folder = runner.latest(RACE/("cuda-"+Trial.name), attempt)
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
    budget = json.loads((folder/"budget.json").read_bytes())
    receipt, = budget["history"]
    assert receipt["zero_balance"] is True and budget["metered"] == 0
    assert sha256(json.dumps(report["source"], sort_keys=True).encode()).hexdigest() == source
    check_header((folder/"source"/parent.HEADER).read_text())
    print("Report, estimated and billed CU", receipt["report_sha256"],
          budget["elapsed_estimate"], budget["metered"])
    print("Meter readings, build, trial, elapsed and release delay s",
          len(receipt["meter_checks"]), report["build_seconds"], report["trial_seconds"],
          receipt["released"]-receipt["started"], receipt["released"]-receipt["received"])
    return assess(report)


def main():
    gfn_t4.require(__debug__, "enable connected checks")
    if "--remote" in sys.argv or sys.argv[1:] == ["--status"]:
        return gfn_t4.main(Trial, __doc__)
    from gfn_discovery_match_t4 import manifest
    import gfn_discovery_even_connected_receipt as receipt

    parser = ArgumentParser(description=__doc__, allow_abbrev=False)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--run", metavar="MANIFEST")
    mode.add_argument("--verify", metavar="ATTEMPT")
    args = parser.parse_args()
    data, _ = gfn_t4.package(gfn_t4.supervisor(Trial))
    digest = manifest(data)
    print("Source manifest", len(data), digest)
    assert receipt.ORDERS == ORDERS and receipt.SUCCESS == Trial.success
    receipt.self_test()
    if args.verify:
        return verify(args.verify, digest)
    preflight(data)
    if args.run:
        from gfn_inverse_t4 import run_free

        gfn_t4.require(args.run == digest, "unexpected connected sources")
        Trial.payload = staticmethod(lambda: data)
        report = run_free(Trial)
        verify(report["attempt"], digest)


if __name__ == "__main__":
    main()
