"""Compare the eight-column and K boundaries on identical d=484 mixed powers."""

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
SIGNED_MANIFEST = "9d2f14b6a5629e6eedebd175868a5a3e76aede1983d3a1ca15aaa1ca2f7ed5bc"
HEADER = "gfn_discovery_resident.cuh"
PHASE = "resident_phase.inc"
SEGMENT = "gfn_resident_segment.cuh"
ORDERS = ("KR", "RK", "KR", "RK", "RK", "KR", "KR", "RK")


def comparison(source):
    """Keep the reference, timing, restores and equality checks of the signed trial."""
    from gfn_five_sources import _replace

    source = _replace(source, '#include "gfn_middle_segment.cuh"\n#include "gfn_signed_segment.cuh"',
                      f'#include "{SEGMENT}"')
    orders = ",".join(json.dumps(order) for order in ORDERS)
    start = source.index("constexpr char order")
    end = source.index("constexpr int threes", start)
    source = source[:start]+"constexpr char order[groups][3] = {"+orders+"};\n"+source[end:]
    source = _replace(source, "K and the two signed variants", "K and the resident boundary")
    source = _replace(source, "&active,kernel,1024,65536",
                      "&active,kernel,arm=='K' ? folded_ring::block_threads : resident::rows,65536")
    start = source.index("    void compare(")
    end = source.index("        publication::GpuSensor", start)
    source = source[:start]+"    void compare(const folded_transform::Bank* k) {\n"+source[end:]
    source = _replace(source, "slot<3", "slot<2")
    source = _replace(source, "sensor.sample(r,3)", "sensor.sample(r,2)")
    start = source.index("                case 'M':")
    end = source.index("                default:", start)
    source = source[:start]+"""                case 'R':
                    run(r,slot,resident_segment::Buffers{state.image,work,k,state.draws,
                                                        state.bits,arms[1].next});
                    break;
"""+source[end:]
    start = source.index("    auto* m = initialize(")
    end = source.index("    free_buffers();", start)
    source = source[:start]+"""    auto* r = initialize('R',resident_segment::resources,folded_transform::roots,
                         resident::pipeline<1>,resident::pipeline<3>,control);
    // Measure both setups. Use exactly the same root addresses for both arms.
    check(cudaFree(r));
    Comparison comparison;
    Reference reference;
    comparison.compare(k);
    comparison.verify(reference);
    check(cudaFree(k));
"""+source[end:]
    return _replace(source, "PASS SIGNED MIDDLE", Trial.success)


def integrate(data):
    """Use one K bank, middle, exterior and dispatch. Only R needs the extra recovery."""
    import gfn_discovery_resident as resident
    from gfn_discovery_match_t4 import isolate
    from gfn_discovery_parity_kernel import plan
    from gfn_discovery_resident_launch import segment

    def folded(body):
        return skipped.isolate(isolate(body))

    base = resident.sources(plan())
    generated = resident.payload(base, "four")
    for name in (resident.rounded.LAYOUT, "gfn_discovery_direct_plan.h"):
        assert data[folded(name)] == folded(generated[name])
    carry = resident.kernel.CARRY
    extra = folded(generated[carry])
    start = extra.index("template<int A>\nDIRECT_STEP First resident_recover(")
    end = extra.index("\n}\n", start)+3
    assert extra[:start]+extra[end:] == data[carry]
    data[carry] = extra
    data[PHASE] = folded(generated[PHASE])
    data[HEADER] = folded(generated[HEADER])
    data[SEGMENT] = folded(segment()).replace("folded_segment", "resident_segment")
    assert data[SEGMENT].count("resident::pipeline<") == 4
    data[parent.UNIT] = comparison(data[parent.UNIT])


class Trial(PARENT):
    name = "gfn-discovery-resident-484"
    identity = dict(calibration=name, multiplier=484, steps=6364, scored_steps=19008,
                    order=list(ORDERS))
    driver = DRIVER
    files = (*PARENT.files, DRIVER, HEADER, PHASE, SEGMENT)
    window = 660
    success = "PASS RESIDENT"

    @staticmethod
    def payload():
        from gfn_discovery_match_t4 import manifest
        from gfn_discovery_signed_middle_t4 import Trial as Signed

        original = Signed.payload()
        gfn_t4.require(manifest(original) == SIGNED_MANIFEST, "signed parent source drift")
        data = {name: original[name] for name in PARENT.files}
        integrate(data)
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
    assert sum(body.count("static __constant__ U dispatch_words[")
               for name, body in data.items() if name.endswith(".cuh")) == 2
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
        for factor in (1, 3):
            for stem in ("parity", "folded"):
                symbol = f"_ZN11{stem}_ring8pipelineILi{factor}EEE"
                (body, ops), = [(b, o) for name, b, o in kernels if name.startswith(symbol)]
                assert ops["ld.global.b8"] == 4 and ops["st.global.b8"] == 1
                assert ops["ld.const.b32"] == ops["bar.sync"] == ops["bar.warp.sync"] == 1
                assert body.count("barrier.sync 1, 512;")==2 and body.count("barrier.sync 2, 512;")==1
                print(stem, factor, "PTX instructions", ops.total())
            symbol = f"_ZN8resident8pipelineILi{factor}EEEvPjPKN16folded_transform4BankEPKtPKhPh"
            (ops,) = [o for name, _, o in kernels if name == symbol]
            print("resident", factor, "PTX instructions, barriers, shuffles",
                  ops.total(), ops["bar.sync"], ops["shfl.sync.bfly.b32"])
            assert ops["bar.sync"] and ops["shfl.sync.bfly.b32"] and not ops["ld.const.b32"]
        print("Worker, exponent and device entries passed", len(kernels))


def verify(attempt):
    from gfn_discovery_match_t4 import manifest
    from gfn_discovery_middle_reference import check_header
    from gfn_discovery_resident_receipt import assess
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
    timing, *prices = assess(report)["R"]
    if timing:
        from gfn_discovery_resident_price import evaluate

        print("Eligible for independent confirmation", evaluate(*prices))
    else:
        print("Timing gate failed. No campaign credit.")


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
    from gfn_discovery_resident_receipt import ORDERS as expected, SUCCESS, self_test

    assert expected == ORDERS and SUCCESS == Trial.success
    data, _ = gfn_t4.package(gfn_t4.supervisor(Trial))
    digest = manifest(data)
    print("Source manifest", len(data), digest)
    preflight(data)
    self_test()
    if args.run:
        from gfn_inverse_t4 import run_free

        gfn_t4.require(args.run == digest, "source changed since preflight")
        Trial.payload = staticmethod(lambda: data)
        report = run_free(Trial)
        verify(report["attempt"])


if __name__ == "__main__":
    main()
