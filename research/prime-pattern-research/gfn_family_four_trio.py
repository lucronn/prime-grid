"""Compare deployed, separate and grouped prime screening in one supervised T4 trial."""

from argparse import ArgumentParser
from array import array
from contextlib import redirect_stdout
from hashlib import sha256
import json
from pathlib import Path
from subprocess import PIPE, run
import sys
from tempfile import TemporaryDirectory

import gfn_family_four_wave_t4 as prior
import gfn_t4


DRIVER = Path(__file__).name
TRIAL = Path(__file__).with_suffix(".cuh").name
SENSOR = "gfn_warp_sensor.cuh"
GROUPED = "grouped_wave.cuh"
ROOTS = "gfn_family_four_roots.cuh"
ORIGINAL = (
    "c004dbc3c1c2e6437a0362595497c316f0e318e8a7b25135bc8eca1c1ccfab5d",
    "e7f0b41ebf309500c685248e51ce252effe9a027e9cab365ca8a3c3ca631cc67",
)


def payload(index):
    import gfn_family_four_roots as roots
    from gfn_discovery_grid_reference import fold
    from gfn_discovery_match_t4 import manifest
    from gfn_five_sources import _replace

    data = prior.payload(index)
    assert manifest(data) == ORIGINAL[index]
    for name in (DRIVER, TRIAL, ROOTS, SENSOR):
        data[name] = (gfn_t4.DIR/name).read_text()

    base = bytes.fromhex(data["wave.hex"])
    plan, _, _ = roots.build(base)
    assert plan.startswith(base) and len(plan) == 82708
    data["grouped.hex"] = plan.hex()
    data[prior.HEADER] += f"constexpr W grouped_hash = {fold(array('I', plan))}ULL;\n"

    # Compile the same audited body under another namespace. Both arms
    # use the same gate, tags, and exact host and device checks.
    join = roots.grouped(data["gfn_family_four_wave.cuh"], len(plan))
    data[GROUPED] = _replace(join, "namespace four_wave {", """namespace grouped_wave {
using four_wave::inverse128;
using four_wave::tag;
using four_wave::confirm;""")
    source = data[prior.UNIT]
    first = source.index("void load_wave(")
    last = source.index("Big multiply(", first)
    loader = source[first:last].replace("four_wave::", "grouped_wave::")
    loader = loader.replace("load_wave(", "load_grouped(").replace("wave.hex", "grouped.hex")
    loader = loader.replace("wave_hash", "grouped_hash")
    source = source[:last]+loader+source[last:]
    source = _replace(source, "PASS FOUR WAVE", "PASS FOUR TRIO")
    data[prior.UNIT] = f'#include <dlfcn.h>\n'+_replace(
        source, '#include "gfn_family_four_wave.cuh"',
        '#include "gfn_family_four_wave.cuh"\n#include "grouped_wave.cuh"')

    wrapper = data[prior.TRIAL].split("void trial()")[0]
    grouped = wrapper.replace("Wave", "Grouped").replace("four_wave::", "grouped_wave::")
    grouped = _replace(grouped, "load_wave(plan)", "load_grouped(plan)")
    grouped = _replace(grouped, "length,1u,r.masked", "length,2u,r.masked")
    data[prior.TRIAL] = wrapper+grouped+f'#include "{TRIAL}"\n'
    return data


def configuration(index):
    original = prior.configuration(index)

    class Trial(original):
        name = f"gfn-family-four-trio-{index}"
        driver = DRIVER
        files = (*original.files, DRIVER, TRIAL, ROOTS, SENSOR, GROUPED, "grouped.hex")
        identity = dict(original.identity, calibration=name, ladders=[159, 96])
        success = "PASS FOUR TRIO"

        @staticmethod
        def build(compiler, local_gmp):
            return [*original.build(compiler, local_gmp), "-ldl"]

        @staticmethod
        def payload():
            return payload(index)

    return Trial


def serial(folder, data):
    """Run the three compiled wrappers and controls in the serial harness."""
    import gfn_family_four_wave_preflight as old
    from gfn_family_four_trio_score import controls
    from gfn_five_sources import _replace

    dispatch = _replace(old.SERIAL_GATE, "if (arm) join<true>", "if (arm) fingerprint::screen")
    dispatch = _replace(dispatch, "else join<false>", "else join<true>")
    source = old.serial_source(folder, data, dispatch)
    gate = _replace((folder/prior.GATE).read_text(), old.SERIAL, old.serial_prefix())
    (folder/prior.GATE).write_text(gate)
    (folder/prior.FINGERPRINT).write_text("#define FINGERPRINT_SERIAL\n"+data[prior.FINGERPRINT])
    wrappers = data[prior.TRIAL].split(f'#include "{TRIAL}"')[0]
    for launch, count in (("four_gate::gate<<<blocks,256>>>", "blocks"),
                          ("four_wave::screen<320><<<n,threads>>>", "n"),
                          ("grouped_wave::screen<320><<<n,threads>>>", "n")):
        assert wrappers.count(launch) == (2 if count == "blocks" else 1)
        loop = f"for (blockIdx.x=0; blockIdx.x<{count}; ++blockIdx.x) "
        wrappers = wrappers.replace(launch, loop+launch.split("<<<")[0])
    assert wrappers.count("check(cudaGetLastError());") == 4
    wrappers = wrappers.replace("check(cudaGetLastError());", "")
    body = data[TRIAL]
    checks = body[body.index("void same_fourth"):body.index("void trial()")]
    code = "#define FOUR_WAVE_SERIAL\n"+source.removesuffix("} // namespace\n")
    code += wrappers+checks+"""} // namespace
int main() {
    Screen screen;
    Wave wave;
    Grouped grouped;
    controls_trio(screen,wave,grouped);
}
"""
    (folder/"serial.cpp").write_text(code)
    run(["clang++", "-std=c++17", "-O3", "-fsanitize=undefined", "-fno-sanitize-recover=all",
         "serial.cpp", "-o", "serial"], check=True, cwd=folder, timeout=40)
    output = run([folder/"serial"], cwd=folder, stdout=PIPE, text=True, timeout=50, check=True)
    rows = output.stdout.splitlines()
    lines = iter(rows)
    elapsed = controls(lines)
    assert next(lines, None) is None and len(rows) == 42
    print("Verified 42 serialized controls, seconds", elapsed)
    print("Probes by triple", *(row.split()[7] for row in rows))


def preflight(trial, data):
    from gfn_family_four_trio_score import self_test
    from gfn_family_four_wave_preflight import BUILTINS, HOST, RUNTIME

    self_test()
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, body in data.items():
            (folder/name).write_text(body)
        check = f"""
from gfn_discovery_grid_case import RUN
from gfn_family_four_trio import configuration
trial = configuration(RUN)
assert trial.files == {trial.files!r} and trial.identity == {trial.identity!r}
assert trial.driver == {DRIVER!r} and trial.success == {trial.success!r}
assert trial.build("g++-13", False) == {trial.build("g++-13", False)!r}
"""
        run([sys.executable, "-B", "-E", "-S", "-c", check], cwd=folder, check=True, timeout=10)
        (folder/"cuda_runtime.h").write_text(RUNTIME+HOST+BUILTINS)
        run(["/opt/homebrew/opt/llvm@22/bin/clang++", "-std=c++17", "-I.", "-x", "cuda",
             "--cuda-gpu-arch=sm_75", "-nocudainc", "-nocudalib", "-include", "cuda_runtime.h",
             "-fsyntax-only", prior.UNIT], cwd=folder, check=True, timeout=30)
        serial(folder, data)
    print("Verified isolated worker, Clang sm_75 syntax and control triples")


def verify(trial, attempt, index, data):
    from gfn_family_four_trio_score import verify as score
    from mersenne_guarded_replay import RACE

    runner = gfn_t4.supervisor(trial)
    folder = runner.latest(RACE/("cuda-"+trial.name), attempt)
    ledger = json.loads((folder/"budget.json").read_bytes())
    entry, = ledger["history"]
    assert entry["zero_balance"] is True and ledger["metered"] == 0
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
    assert report["source"] == {k: sha256(v.encode()).hexdigest() for k,v in data.items()}
    print("Verified", attempt, entry["report_sha256"], "billed CU", ledger["metered"])
    print("Build, trial, receipt, release, checks", report["build_seconds"], report["trial_seconds"],
          entry["received"]-entry["started"], entry["released"]-entry["started"],
          len(entry["meter_checks"]))
    return score(report, index)


def main():
    if not __debug__:
        raise RuntimeError("Enable source, integrity and timing checks")
    if "--remote" in sys.argv:
        from gfn_discovery_grid_case import RUN
        return gfn_t4.main(configuration(RUN), __doc__)
    cli = ArgumentParser(description=__doc__, allow_abbrev=False)
    cli.add_argument("--replication", action="store_true")
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--status", action="store_true")
    mode.add_argument("--run", metavar="MANIFEST")
    mode.add_argument("--verify", metavar="ATTEMPT")
    args = cli.parse_args()
    index = int(args.replication)
    trial = configuration(index)
    if args.status:
        sys.argv[1:] = ["--status"]
        return gfn_t4.main(trial, __doc__)

    from gfn_discovery_match_t4 import manifest

    data, _ = gfn_t4.package(gfn_t4.supervisor(trial))
    digest = manifest(data)
    print("Manifest", digest)
    if args.verify:
        return verify(trial, args.verify, index, data)
    preflight(trial, data)
    if args.run:
        from gfn_inverse_t4 import run_free

        gfn_t4.require(args.run == digest, "source changed since preflight")
        trial.payload = staticmethod(lambda: data)
        report = run_free(trial)
        return verify(trial, report["attempt"], index, data)


if __name__ == "__main__":
    main()
