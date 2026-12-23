"""Run or verify a zero-balance T4 comparison of two staged prime-search kernels."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from hashlib import sha256
import json
from pathlib import Path
import re
from subprocess import run
import sys
from tempfile import TemporaryDirectory

import gfn_t4


DRIVER = Path(__file__).name
ELF = "gfn_family_four_timing_elf.py"
UNIT = "gfn_discovery_rotated_trial.cu"
ARM = "gfn_discovery_rotated_arm.cuh"
SENSOR = "gfn_warp_sensor.cuh"
DISPATCH = ("control.cu", "proposal.cu")
ORDERS = ["KB", "BK", "BK", "KB", "KB", "BK", "BK", "KB"]
Z = 596_303_557_241
RADIX = 4*Z**4


def expand(files, roots, includes):
    """Keep the header guard scope local to each namespace and translation unit."""
    used = set()

    def read(name):
        if name in used:
            return ""
        used.add(name)
        source = files[name].replace("#pragma once", "")
        return re.sub(r'^#include [<"](gfn_[^>"]+)[>"][ \t]*$', lambda m: read(m[1])+"\n",
                      source, flags=re.MULTILINE)

    body = "\n".join(read(name) for name in roots)
    for include in re.findall(r"^#include .+$", body, re.MULTILINE):
        assert include in includes, include
    return re.sub(r"^#include .+$", "", body, flags=re.MULTILINE), used


def arm(namespace, radix, bits, includes):
    import gfn_discovery_rotated_checkpoint as cp
    import gfn_family_four_connected as prior
    from gfn_discovery_parity_schedule import initializer, witness
    from gfn_family_column import TABLE, MAPPED_TABLE
    from gfn_fourth_link import LINK, UNIT as old_unit, linked

    files = linked(radix, False)
    del files[old_unit]
    if radix is None:
        p = cp.control_plan()
        words, bit = witness(p)
        files[cp.boundary.TABLES] = cp.tables(p)
        files[cp.CONSTANTS] = cp.constants(p)
        files[cp.WEIGHTS] = cp.ordinary.carry_table(p.radix, from_witness=True)
    else:
        assert radix == RADIX and Z == 805_003*740_747
        assert pow(radix, prior.N, prior.FACTOR) == prior.FACTOR-1
        assert prior.interval_counts(prior.proof_prefix(Z)) == prior.interval_counts(bits)
        p = cp.plan(radix)
        digit = -3*p.s
        words = [digit*scale % q for q, _, _, scale in p.fields]
        bit = digit & 1
        files.update(prior.tables(radix))

    for name in (cp.HEADER, "gfn_discovery_boundary.cuh", "gfn_discovery_rotated_compare.h",
                 "gfn_discovery_ordinary_compare.h", "gfn_discovery_ordinary_carry.cuh",
                 "gfn_discovery_ordinary_ntt.cuh"):
        files[name] = (gfn_t4.DIR/name).read_text()

    roots = ("gfn_discovery_parity_segment.cuh", cp.HEADER, "gfn_discovery_rotated_compare.h",
             "gfn_discovery_ordinary_carry.cuh", "gfn_discovery_ordinary_ntt.cuh")
    main, headers = expand(files, roots, includes)
    dispatch, modules = expand(files, (LINK,), includes)
    assert headers | modules == files.keys()
    assert {TABLE, MAPPED_TABLE} <= modules - headers
    assert "dispatch_words" not in main and "sizeof(dispatch_words)==48640" in dispatch
    assert dispatch.lstrip().startswith("#define COLUMN_KERNELS")
    for scalar in (1, 3):
        assert main.count(f"column_entry::s{scalar}()") == 2
        assert dispatch.count(f"return ring::pipeline<{scalar}>;") == 1
    schedule = f"""
constexpr char exponent_bits[] = "{bits}";
constexpr U witness[] = {initializer(words)};
constexpr uint8_t witness_parity = {bit};
"""
    return main+"\nusing timing::U;\n"+schedule, f"{includes}\nnamespace {namespace} {{\n{dispatch}\n}}\n"


def payload():
    from gfn_discovery_middle_reference import check_header, exponent, schedule
    from gfn_five_sources import _replace

    data = {name: (gfn_t4.DIR/name).read_text()
            for name in (DRIVER, ELF, gfn_t4.DRIVER, UNIT, ARM, SENSOR)}
    worker = _replace(data[gfn_t4.DRIVER], "task.stderr[-16000:]", "task.stderr[-96000:]")
    launch = '        execute("trial", ["./check"])'
    data[gfn_t4.DRIVER] = _replace(worker, launch,
                                  "        from gfn_family_four_timing_elf import inspect_device\n"
                                  "        inspect_device(report, execute)\n"+launch)
    unit = _replace(data[UNIT], "constexpr int pairs = 6;", "constexpr int pairs = 8;")
    order = ",".join(json.dumps(order) for order in ORDERS)
    unit = _replace(unit, '{"KB","BK","BK","KB","KB","BK"}', "{"+order+"}")
    data[UNIT] = "#include <stddef.h>\n#include <string.h>\n"+unit
    includes = data[UNIT].split("namespace timing {")[0]
    bits = exponent(schedule.plan())
    data["incumbent.h"], data[DISPATCH[0]] = arm("control", None, bits, includes)
    data["fourth.h"], data[DISPATCH[1]] = arm("proposal", RADIX, bits, includes)
    assert check_header(data["incumbent.h"].rsplit("using timing::U;\n", 1)[1]) == bits

    # All four plain trials branch from the same mixed endpoint.
    body = _replace(data[ARM], "const int offset = warm+1+(r/2)*mixed;",
                    "const int phase = std::min(r/2,2);\n        const int offset = warm+1+phase*mixed;")
    body = _replace(body, "saved[2*(r/2)]", "saved[2*phase]")
    body = _replace(body, "warm+(r/2)*mixed+", "warm+std::min(r/2,2)*mixed+")
    data[ARM] = _replace(body, "The final pair\n        // forks", "The final four pairs\n        // fork")
    return data


class Trial(gfn_t4.Trial):
    name = "gfn-family-four-timing"
    identity = dict(calibration=name, inputs=[484, Z], offsets=[29, 1613, 3197],
                    steps=[1584, 1584, 1537], orders=ORDERS, script=484)
    driver = DRIVER
    files = (DRIVER, ELF, gfn_t4.DRIVER, UNIT, ARM, SENSOR, *DISPATCH, "incumbent.h", "fourth.h")
    window = 840
    success = "PASS ROTATED PAIR"
    payload = staticmethod(payload)

    @staticmethod
    def build(compiler, local_gmp):
        command = gfn_t4.build(compiler, local_gmp)
        index = command.index("gfn_product.cu")
        command[index:index+2] = ["-Xptxas=-v", UNIT, *DISPATCH, "-ldl"]
        command.remove(f"-DQUARTET_ODD={gfn_t4.ODD}")
        return command


def check_kernels(main, dispatch, name):
    entries = [(k,b,o) for k,b,o in main if name in k]
    assert len(entries) == 17 and len(dispatch) == 2
    assert not any("pipeline" in k for k,_,_ in entries)
    for factor in (1, 3):
        token = f"4ring8pipelineILi{factor}EEE"
        (body, ops), = [(b,o) for k,b,o in dispatch if name in k and token in k]
        assert ops["ld.global.b8"] == 4 and ops["st.global.b8"] == 1
        assert ops["ld.const.b32"] == ops["bar.sync"] == 2
        assert body.count("barrier.sync 1, 512;") == 2
        assert body.count("barrier.sync 2, 512;") == 1
    for role, stores in (("stage",12), ("recover",11), ("verify",0), ("refresh",11)):
        (body, ops), = [(b,o) for k,b,o in entries if "rotated_checkpoint" in k and role in k]
        assert ops["st.global.b32"] == stores and "ld.global" in body
        assert ops["st.global.b8"] == int(role in ("recover","refresh"))
        if role in ("verify","refresh"):
            assert "atom." in body or "red." in body
    print(name, "checkpoint, parity and isolated dispatch checks", len(entries), len(dispatch))


def preflight(data):
    import gfn_discovery_rotated_checkpoint as cp
    import gfn_discovery_shift_launch as sdk
    from gfn_family_four_connected import tables
    from gfn_discovery_match_preflight import DECLARATIONS
    from gfn_discovery_mont_pair import FUNNEL
    from gfn_dither_columns_ptx import kernel_bodies

    with TemporaryDirectory() as temp:
        folder = Path(temp)
        for name, body in data.items():
            (folder/name).write_text(body)
        worker = f"""
from {Path(DRIVER).stem} import Trial
from gfn_family_four_timing_elf import inspect_device, validate
assert Trial.files == {Trial.files!r}
assert Trial.identity == {Trial.identity!r}
assert Trial.build('g++-13', True) == {Trial.build('g++-13', True)!r}
assert Trial.build('g++', False) == {Trial.build('g++', False)!r}
"""
        run([sys.executable, "-B", "-E", "-S", "-c", worker], cwd=folder, check=True, timeout=15)
        # The common multiplier script differs from B's actual proof prefix.
        for name, source in tables(RADIX).items():
            assert source.replace("#pragma once", "") in data["fourth.h"]
            (folder/name).write_text(source)
        cp.reference_schedule(folder, data["fourth.h"].rsplit("using timing::U;\n", 1)[1])
        runtime = sdk.RUNTIME+sdk.WARP+sdk.EXTRA+sdk.SHUFFLE+sdk.HOST+DECLARATIONS+FUNNEL
        (folder/"cuda_runtime.h").write_text(runtime)
        (folder/"cooperative_groups.h").write_text(sdk.STUB)
        (folder/"sys").mkdir()
        (folder/"sys/random.h").write_text("#pragma once\n")
        flags = ["-isystem", "/opt/homebrew/include"]
        kernels = {}
        for unit in (UNIT, *DISPATCH):
            run([sdk.CLANG, "-std=c++17", "-I.", "-x", "cuda", "--cuda-gpu-arch=sm_75",
                 "-nocudainc", "-nocudalib", "-fsyntax-only", *flags, unit],
                cwd=folder, check=True, timeout=60)
            kernels[unit] = list(kernel_bodies(folder, f"#include <{unit}>\n", *flags))
        assert len(kernels[UNIT]) == 34
        assert len({k for group in kernels.values() for k,_,_ in group}) == 38
        for unit in DISPATCH:
            check_kernels(kernels[UNIT], kernels[unit], Path(unit).stem)


def verify(attempt):
    from gfn_family_four_timing_elf import validate
    from gfn_family_four_timing_score import assess
    from mersenne_guarded_replay import RACE

    runner = gfn_t4.supervisor(Trial)
    folder = runner.latest(RACE/("cuda-"+Trial.name), attempt)
    ledger = json.loads((folder/"budget.json").read_bytes())
    receipt, = ledger["history"]
    assert receipt["zero_balance"] is True and ledger["metered"] == 0
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
    assert report["source"] == {k: sha256(v.encode()).hexdigest() for k,v in Trial.payload().items()}
    validate(report)
    print("sm_75 checked two dispatch images and 14 timed kernels, 10 fixed instruction hashes")
    print("Attempt, report hash", attempt, receipt["report_sha256"])
    print("Build, trial, lease seconds, checks, estimated and billed CU",
          report["build_seconds"], report["trial_seconds"], receipt["released"]-receipt["started"],
          len(receipt["meter_checks"]), ledger["elapsed_estimate"], ledger["metered"])
    return assess(report["trial"])


def main():
    if not __debug__:
        raise RuntimeError("Enable source and trial checks")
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
    from gfn_family_four_timing_score import self_test

    data, _ = gfn_t4.package(gfn_t4.supervisor(Trial))
    digest = manifest(data)
    print("Source manifest", digest)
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
