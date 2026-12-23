"""Time two root-reuse kernels with one K dispatch, input, and bank on a T4."""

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
SASS = "gfn_discovery_middle_reuse_sass.py"
HEADER = "gfn_reuse_transform.cuh"
ORDERS = ("KBN", "NBK", "KNB", "BNK", "NBK", "KBN", "BKN", "NKB")
KERNELS = {"N": "negate", "B": "both"}


def transform(control):
    """Use the two audited middle functions with K's actual Bank type."""
    from gfn_discovery_match_t4 import isolate
    from gfn_discovery_middle_reuse import variant
    from gfn_discovery_parity_kernel import rounded, sources
    from gfn_five_sources import _replace

    original = sources()

    def layout(mode):
        data = variant(original, "shared_"+mode)
        return skipped.isolate(isolate(data[rounded.LAYOUT]))

    base = layout("negate")
    restricted = layout("both")
    assert _replace(base, "middle(U* data, const Bank* roots)",
                    "middle(U* data, const Bank* __restrict__ roots)") == restricted
    # The layout, root initializer and all addresses agree with K. Import
    # its types explicitly so every access has the allocation's real type.
    first = base.index("struct alignas(16) RootTwin")
    load = base.index("template<int Base, bool Back=false>")
    assert base[:load] == control[:load]
    result = base[:first].replace("namespace folded_transform {", "namespace reuse_transform {")
    result += """using folded_transform::RootTwin;
using folded_transform::Bank;
namespace detail {
using folded_transform::detail::unit_slot;
"""
    columns = base.index("template<bool Inverse>\n__global__ void __launch_bounds__(512,2) columns")
    tile = base.index("PAIR_INLINE int tile_offset", columns)
    middle = base.index("__global__ void __launch_bounds__(256,3) middle")
    result += base[load:columns]+base[tile:middle]
    for mode, source in (("negate", base), ("both", restricted)):
        end = source.index("\n#endif\n} // namespace detail", middle)
        result += _replace(source[middle:end], " middle(", f" {mode}(")+"\n"
    result += "#endif\n} // namespace detail\n} // namespace reuse_transform\n#undef PAIR_INLINE\n"
    assert result.count("__global__") == 2 and result.count("__restrict__") == 1
    return result


def integrate(data):
    """Vary the launch and its resource check together, retaining K's exterior."""
    from gfn_five_sources import _replace

    data[HEADER] = transform(data[skipped.KERNELS[skipped.TRANSFORM]])
    segment = data["gfn_skipped_segment.cuh"]
    assert segment.count("kernels::middle") == 2
    for name in KERNELS.values():
        body = segment.replace("folded_segment", name+"_segment")
        body = body.replace("kernels::middle", "reuse_transform::detail::"+name)
        data[f"gfn_{name}_segment.cuh"] = f'#include "{HEADER}"\n'+body

    source = data[parent.UNIT]
    for old, new in (("middle", "negate"), ("signed", "both")):
        source = source.replace(f"gfn_{old}_segment.cuh", f"gfn_{new}_segment.cuh")
        source = source.replace(old+"_segment::", new+"_segment::")
        source = source.replace(old+"_ring::", "folded_ring::")
        source = source.replace(old+"_transform::", "folded_transform::")
    for old, new in (("M", "N"), ("E", "B")):
        assert source.count(f"'{old}'") == 2
        source = source.replace(f"'{old}'", f"'{new}'")
    start = source.index("constexpr char order")
    end = source.index("constexpr int threes", start)
    orders = ",".join(json.dumps(o) for o in ORDERS)
    source = source[:start]+"constexpr char order[groups][4] = {"+orders+"};\n"+source[end:]
    start = source.index("    void compare(")
    end = source.index("        publication::GpuSensor", start)
    source = source[:start]+"    void compare(const folded_transform::Bank* k) {\n"+source[end:]
    for name, pointer in (("negate", "m"), ("both", "e")):
        engine = name+"_segment::Buffers{state.image,work,"
        source = _replace(source, engine+pointer+",", engine+"k,")
    start = source.index("    Comparison comparison;")
    end = source.index("    free_buffers();", start)
    source = source[:start]+"""    // Setup for each arm was measured above. Use one root address in all runs.
    check(cudaFree(m));
    check(cudaFree(e));
    Comparison comparison;
    Reference reference;
    comparison.compare(k);
    comparison.verify(reference);
    check(cudaFree(k));
"""+source[end:]
    data[parent.UNIT] = _replace(source, "PASS SIGNED MIDDLE", Trial.success)


def instrument(worker):
    """Collect instruction counts from the linked image outside the timing windows."""
    from gfn_five_sources import _replace

    trial = '        execute("trial", ["./check"])'
    return _replace(worker, trial, '''        from gfn_discovery_middle_reuse_sass import summarize
        try:
            execute("sass", ["cuobjdump", "--dump-sass", "check"])
            report["middle"] = summarize(report["sass"])
        except (FileNotFoundError, RuntimeError, ValueError) as error:
            report["disassembly_error"] = str(error)
        finally:
            report.pop("sass", None)
'''+trial)


class Trial(PARENT):
    name = "gfn-discovery-middle-reuse-484"
    identity = dict(calibration=name, multiplier=484, steps=6364, scored_steps=28512,
                    order=list(ORDERS), variants=KERNELS)
    driver = DRIVER
    files = (*PARENT.files, DRIVER, SASS, HEADER, *(f"gfn_{k}_segment.cuh" for k in KERNELS.values()))
    window = 660
    success = "PASS MIDDLE REUSE"

    @staticmethod
    def payload():
        from gfn_discovery_match_t4 import manifest
        from gfn_discovery_resident_t4 import SIGNED_MANIFEST
        from gfn_discovery_signed_middle_t4 import Trial as Signed

        original = Signed.payload()
        gfn_t4.require(manifest(original) == SIGNED_MANIFEST, "signed parent source drift")
        data = {name: original[name] for name in PARENT.files}
        integrate(data)
        data[gfn_t4.DRIVER] = instrument(data[gfn_t4.DRIVER])
        data[DRIVER] = Path(__file__).read_text()
        data[SASS] = (gfn_t4.DIR/SASS).read_text()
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
from gfn_discovery_middle_reuse_sass import summarize
assert Trial.files == {Trial.files!r}
assert Trial.identity == {Trial.identity!r}
assert Trial.window == 660 and Trial.driver == {DRIVER!r}
assert Trial.build('g++-13', True) == {Trial.build('g++-13', True)!r}
assert Trial.build('g++', False) == {Trial.build('g++', False)!r}
"""
        run([sys.executable, "-B", "-E", "-S", "-c", worker], cwd=folder, check=True, timeout=20)
        # Only the header-free Clang check needs a definition of the CUDA intrinsic.
        funnel = """
__device__ inline unsigned __funnelshift_l(unsigned lo, unsigned hi, unsigned shift) {
    unsigned value;
    asm("shf.l.wrap.b32 %0, %1, %2, %3;" : "=r"(value) : "r"(lo), "r"(hi), "r"(shift));
    return value;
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
        assert len(kernels) == len({k for k, _, _ in kernels}) == 27
        for stem in ("parity", "folded"):
            for factor in (1, 3):
                symbol = f"_ZN11{stem}_ring8pipelineILi{factor}EEE"
                (body, ops), = [(b, o) for name, b, o in kernels if name.startswith(symbol)]
                assert ops["ld.global.b8"] == 4 and ops["st.global.b8"] == 1
                assert ops["ld.const.b32"] == ops["bar.sync"] == ops["bar.warp.sync"] == 1
                assert body.count("barrier.sync 1, 512;") == 2 and body.count("barrier.sync 2, 512;") == 1
        for arm, entry in KERNELS.items():
            symbol = f"_ZN15reuse_transform6detail{len(entry)}{entry}EPjPKN16folded_transform4BankE"
            (ops,) = [o for name, _, o in kernels if name == symbol]
            assert ops["bar.sync"] == ops["bar.warp.sync"] == 2
            print(arm, symbol, "PTX instructions", ops.total())
        print("Worker, exponent, device entries and barriers passed", len(kernels))


def verify(attempt):
    from gfn_discovery_match_t4 import manifest
    from gfn_discovery_middle_reference import check_header
    from gfn_discovery_middle_reuse_receipt import assess
    from gfn_discovery_middle_reuse_sass import verify as verify_sass
    from gfn_discovery_resident_price import evaluate
    from mersenne_guarded_replay import RACE

    runner = gfn_t4.supervisor(Trial)
    folder = runner.latest(RACE/("cuda-"+Trial.name), attempt)
    ledger = json.loads((folder/"budget.json").read_bytes())
    receipt, = ledger["history"]
    assert receipt["zero_balance"] is True and ledger["metered"] == 0
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
    data = Trial.payload()
    assert report["source"] == {k: sha256(v.encode()).hexdigest() for k, v in data.items()}
    check_header((folder/"source"/parent.HEADER).read_text())
    print("Attempt, digest, source manifest", attempt, receipt["report_sha256"], manifest(data))
    print("Build, trial, lease seconds, checks, estimated and billed CU",
          report["build_seconds"], report["trial_seconds"], receipt["released"]-receipt["started"],
          len(receipt["meter_checks"]), ledger["elapsed_estimate"], ledger["metered"])
    if "disassembly_error" in report:
        print("Unverified machine code", report["disassembly_error"])
        differences = ["missing native listing"]
    else:
        assert report["sass_exit"] == 0 and report["sass_seconds"] > 0
        print("Linked T4 image", report["middle"])
        differences = verify_sass(report["middle"])
        print("Changes from archived builds", differences)
    for arm, (timing, *prices) in assess(report).items():
        cost = evaluate(*prices)
        print("Confirm separately", arm, timing and cost and not differences,
              "Timing and cost", timing, cost)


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
    from gfn_discovery_middle_reuse_receipt import ORDERS as expected, SUCCESS, self_test

    assert ORDERS == expected and Trial.success == SUCCESS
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
