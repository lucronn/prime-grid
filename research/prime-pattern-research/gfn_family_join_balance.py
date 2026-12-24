"""Compare the 16/12 carry split with the verified fourth-power GPU schedule."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from hashlib import sha256
import json
from pathlib import Path
from subprocess import run
import sys
from tempfile import TemporaryDirectory

import gfn_family_join_warm as warm
import gfn_t4

prior = warm.prior
DRIVER = Path(__file__).name
ARM = "balanced_arm.cuh"
UNIT = "balance.cu"
TABLE = "dca1b2fb7a7531c85b007c658d7a74cce44e164ae19a49cb4a9928032c68fe16"
CYCLE = [order.replace("B", "J").replace("K", "B") for order in prior.ORDERS]


def linked_header(source):
    """Add two checked handles and derive the J launch loop from B."""
    from gfn_five_sources import _replace

    start = source.index("inline void enqueue(", source.index("namespace parity_segment {"))
    end = source.index("inline void advance(", start)
    enqueue = _replace(source[start:end], "void enqueue(", "void balanced(")
    for factor in (1, 3):
        declaration = f"Kernel s{factor}();"
        source = _replace(source, declaration, declaration+f"\nKernel j{factor}();")
        name = f"column_entry::s{factor}()"
        target = f"column_entry::j{factor}()"
        check = f"    verify({name}, ring::block_threads, 1, ring::shared_bytes);"
        source = _replace(source, check, check+"\n"+check.replace(name, target))
        enqueue = _replace(enqueue, name, target)
    marker = "inline void advance(Buffers&"
    return _replace(source, marker, enqueue+marker)


def paired_arm(source):
    from gfn_five_sources import _replace

    source = _replace(source, "void run(int r, const Draws& table)",
                      "void run(int r, const Draws& table, State& cold, bool balanced)")
    source = _replace(source, "const int phase = r/2;", "const int phase = (r%pairs)/2;")
    source = _replace(source, "        segment::advance(live,factors,count,true);", """        if (balanced) {
            segment::validate(live,factors,count);
            segment::balanced(live,factors,count,true);
        } else {
            segment::advance(live,factors,count,true);
        }""")
    source = _replace(source, "        auto& cold = saved[r+1];\n", "")
    return _replace(source, "r,label,offset,count,threes", "r,balanced ? 'J' : label,offset,count,threes")


def paired_unit(source):
    """The first traversal of B supplies the same four cold starts to both arms."""
    import gfn_family_join_stage as stage
    from gfn_five_sources import _replace

    assert CYCLE == stage.ORDERS
    source = _replace(stage.paired_unit(source), stage.OBSERVED, ARM)
    start = source.index("        auto trace =")
    end = source.index("            const double ms =", start)
    source = source[:start]+"""        auto repeated = std::make_unique<State[]>(pairs);
        auto observed = std::make_unique<State[]>(2*pairs);
        for (int r=0; r<2*pairs; ++r) {
"""+source[end:]
    source = _replace(source, """                if (order[r][slot]=='J')
                    b.run(r,table,observed[r],trace.get());
                else
                    b.run(r,table,b.saved[r+1],nullptr);""", """                const bool balanced = order[r%pairs][slot]=='J';
                State& original = r<pairs ? b.saved[r+1] : repeated[r-pairs];
                b.run(r,table,balanced ? observed[r] : original,balanced);""")
    start = source.index('        std::puts("OBSERVED J");')
    end = source.index("    } catch", start)
    return source[:start]+"""        const auto record = [](int r, const State& cold) {
            const int step = warm+((r%pairs)/2+1)*mixed;
            proposal::column_lift::record(step,cold.image.ptr,cold.bits.ptr);
        };
        std::puts("REPEATED B");
        for (int r=0; r<pairs; ++r) record(r,repeated[r]);
        std::puts("BALANCED J");
        for (int r=0; r<2*pairs; ++r) record(r,observed[r]);
        std::puts("PASS BALANCED PAIR");
"""+source[end:]


def verifier(source):
    """Keep all 14 pins, with distinct owners and exact dispatch bytes for J."""
    from gfn_five_sources import _replace

    source += """
for factor in (1, 3):
    PREFIXES[f"J.pipeline{factor}"] = f"_ZN8proposal7balance8pipelineILi{factor}EEE"
"""
    marker = "    expected = constants(4*Z**4)"
    source = _replace(source, marker, marker+"""
    for factor in (1, 3):
        expected[f"J.pipeline{factor}"] = expected[f"B.pipeline{factor}"]""")
    source = _replace(source, '== 3, "expected two isolated dispatch units and common main"',
                      '== 4, "expected three isolated dispatch units and common main"')
    source = _replace(source, '{owners[arm]: DISPATCH for arm in "KB"}',
                      '{owners["K"]: DISPATCH, owners["B"]: DISPATCH, owners["J"]: '+repr(TABLE)+'}')
    return _replace(source, '== 14, "duplicate kernel body"', '== 16, "duplicate kernel body"')


class Trial(warm.Trial):
    name = "gfn-family-join-balance"
    driver = DRIVER
    window = 540
    success = "PASS BALANCED PAIR"
    files = (*warm.Trial.files, DRIVER, ARM, UNIT)
    identity = dict(warm.Trial.identity, calibration=name, orders=CYCLE*2, scored=list(range(8, 16)),
                    balanced_dispatch=TABLE)

    @staticmethod
    def build(compiler, local_gmp):
        command = warm.Trial.build(compiler, local_gmp)
        command.insert(command.index("-ldl"), UNIT)
        return command

    @staticmethod
    def payload():
        import gfn_family_join_stage_control as control
        from gfn_family_join_balance_plan import build

        data = warm.Trial.payload()
        control.self_test(data)
        data[UNIT], digest, _, _ = build(data["proposal.cu"])
        assert digest == TABLE
        data[DRIVER] = Path(__file__).read_text()
        data[ARM] = paired_arm(data[prior.ARM])
        data[prior.UNIT] = paired_unit(data[prior.UNIT])
        data["fourth.h"] = linked_header(data["fourth.h"])
        data[prior.ELF] = verifier(data[prior.ELF])
        return data


def isolated(folder, report=None):
    """Use just the staged files to check worker imports, pins and the receipt."""
    test = f"""
import json, sys
from gfn_family_join_balance import Trial
from gfn_family_four_timing_elf import TEXT, PREFIXES, validate
assert Trial.files == {Trial.files!r}
assert Trial.identity == {Trial.identity!r}
assert Trial.driver == {DRIVER!r} and Trial.window == 540
assert Trial.success == {Trial.success!r}
assert len(TEXT) == 14 and set(PREFIXES) == set(TEXT) | {{"J.pipeline1", "J.pipeline3"}}
for gmp in (True, False):
    assert Trial.build("g++-13", gmp) == {[Trial.build("g++-13", g) for g in (False, True)]!r}[gmp]
report = json.load(sys.stdin)
if report is not None:
    validate(report)
"""
    run([sys.executable, "-B", "-E", "-S", "-c", test], text=True, input=json.dumps(report),
        cwd=folder, check=True, timeout=20)


def check_dispatch(folder):
    import gfn_discovery_shift_launch as sdk
    from gfn_discovery_match_preflight import DECLARATIONS
    from gfn_discovery_mont_pair import FUNNEL
    from gfn_dither_columns_ptx import kernel_bodies

    runtime = sdk.RUNTIME+sdk.WARP+sdk.EXTRA+sdk.SHUFFLE+sdk.HOST+DECLARATIONS+FUNNEL
    (folder/"cuda_runtime.h").write_text(runtime)
    (folder/"cooperative_groups.h").write_text(sdk.STUB)
    (folder/"sys").mkdir()
    (folder/"sys/random.h").write_text("#pragma once\n")
    flags = ["-isystem", "/opt/homebrew/include"]
    run([sdk.CLANG, "-std=c++17", "-I.", "-x", "cuda", "--cuda-gpu-arch=sm_75",
         "-nocudainc", "-nocudalib", "-fsyntax-only", *flags, UNIT],
        cwd=folder, check=True, timeout=60)
    kernels = list(kernel_bodies(folder, f"#include <{UNIT}>\n", *flags))
    assert len(kernels) == 2
    for factor in (1, 3):
        stem = f"_ZN8proposal7balance8pipelineILi{factor}EEE"
        (body, ops), = [(b, o) for k, b, o in kernels if k.startswith(stem)]
        assert ops["ld.global.b8"] == 4 and ops["st.global.b8"] == 1
        assert ops["ld.const.b32"] == ops["bar.sync"] == 2
        assert body.count("barrier.sync 1, 512;") == 2
        assert body.count("barrier.sync 2, 512;") == 1
        print("Balanced pipeline", factor, "PTX operations", sum(ops.values()))


def preflight(data):
    import gfn_family_join_balance_score as score
    from gfn_family_join_balance_cost import compare
    from gfn_family_join_balance_plan import build

    assert Trial.identity["orders"] == list(score.ORDERS) and Trial.success == score.SUCCESS
    score.self_test()
    source, digest, before, after = build(data["proposal.cu"])
    assert source == data[UNIT] and digest == TABLE
    compare(before, after)
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, body in data.items():
            (folder/name).write_text(body)
        isolated(folder)
        check_dispatch(folder)
        warm.short_reference(data, folder)
    prior.preflight(data)
    print("Verified complete layout, both orders, archived reference and 40 device functions")


def verify(data, attempt):
    from gfn_family_join_balance_score import assess, parse
    from mersenne_guarded_replay import RACE

    runner = gfn_t4.supervisor(Trial)
    folder = runner.latest(RACE/("cuda-"+Trial.name), attempt)
    ledger = json.loads((folder/"budget.json").read_bytes())
    entry, = ledger["history"]
    assert entry["zero_balance"] is True and ledger["metered"] == 0
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
    assert report["source"] == {name: sha256(body.encode()).hexdigest() for name, body in data.items()}
    assert report["trial_stderr"] == ""
    with TemporaryDirectory() as tmp:
        for name, body in data.items():
            (Path(tmp)/name).write_text(body)
        isolated(Path(tmp), report)
    rows, _, _ = parse(report["trial"])
    last = rows[15, CYCLE[-1][-1]]
    assert float(last.midpoint+last.wall/2+last.publish+last.restore) < 1000*report["trial_seconds"]
    for factor in (1, 3):
        kernel = report["timing_kernels"][f"J.pipeline{factor}"]
        print("Verified J", factor, "registers, SHA256", kernel["registers"], kernel["digest"])
    print("Verified all 14 earlier kernel hashes, all three dispatch tables, sources and free release")
    print("Attempt, report hash, billed CU", attempt, entry["report_sha256"], ledger["metered"])
    print("Build, trial, receipt, release seconds and meter checks", report["build_seconds"],
          report["trial_seconds"], entry["received"]-entry["started"],
          entry["released"]-entry["started"], len(entry["meter_checks"]))
    print("Trial SHA256", sha256(report["trial"].encode("ascii")).hexdigest())
    return assess(report["trial"])


def main():
    if not __debug__:
        raise RuntimeError("enable source and timing checks")
    if "--remote" in sys.argv or sys.argv[1:] == ["--status"]:
        return gfn_t4.main(Trial, __doc__)
    cli = ArgumentParser(description=__doc__, allow_abbrev=False)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--verify", metavar="ATTEMPT")
    mode.add_argument("--run", metavar="MANIFEST")
    args = cli.parse_args()
    from gfn_discovery_match_t4 import manifest

    data, _ = gfn_t4.package(gfn_t4.supervisor(Trial))
    digest = manifest(data)
    print("Source manifest", digest)
    if args.verify:
        return verify(data, args.verify)
    preflight(data)
    if args.run:
        from gfn_inverse_t4 import run_free

        gfn_t4.require(args.run == digest, "source changed since preflight")
        Trial.payload = staticmethod(lambda: data)
        report = run_free(Trial)
        return verify(data, report["attempt"])


if __name__ == "__main__":
    main()
