"""Check the exact two-arm worker and replay both small schedules under UBSan."""

from hashlib import sha256
from pathlib import Path
from subprocess import PIPE, run
import sys
from tempfile import TemporaryDirectory

from gfn_discovery_fingerprint_t4 import windows
from gfn_discovery_grid_preflight import BUILTINS, HOST, RUNTIME, SERIAL, SERIAL_GATE, serial_source
from gfn_family_four_gate import serial_prefix
from gfn_family_four_wave_plan import DIGEST
from gfn_family_four_wave_receipt import controls, self_test
from gfn_family_four_wave_t4 import FINGERPRINT, GATE, TRIAL, UNIT, configuration
from gfn_five_sources import _replace


def serial(folder, data):
    # Replace launch syntax only. Both wrappers use their actual setup, result
    # checks and audit printing. Use the same control loop as the remote trial.
    dispatch = _replace(SERIAL_GATE, "if (arm) join<true>", "if (arm) fingerprint::screen")
    dispatch = _replace(dispatch, "else join<false>", "else join<true>")
    base = serial_source(folder, data, dispatch)
    gate = _replace((folder/GATE).read_text(), SERIAL, serial_prefix())
    (folder/GATE).write_text(gate)
    (folder/FINGERPRINT).write_text("#define FINGERPRINT_SERIAL\n"+data[FINGERPRINT])

    wrapper, trial = data[TRIAL].split("void trial()")
    wrapper = _replace(wrapper, "four_gate::gate<<<blocks,256>>>",
                       "for (blockIdx.x=0; blockIdx.x<blocks; ++blockIdx.x) four_gate::gate")
    wrapper = _replace(wrapper, "four_wave::screen<320><<<n,threads>>>",
                       "for (blockIdx.x=0; blockIdx.x<n; ++blockIdx.x) four_wave::screen<320>")
    assert wrapper.count("check(cudaGetLastError());") == 2
    wrapper = wrapper.replace("check(cudaGetLastError());", "")
    loop = trial[trial.index("    static_assert(sizeof(controls)"):trial.index("    screen.run(81,")]
    code = ("#define FOUR_WAVE_SERIAL\n" + base.removesuffix("} // namespace\n") + wrapper
            + "} // namespace\nint main() {\n    Screen screen;\n    Wave wave;\n" + loop + "}\n")
    (folder/"serial.cpp").write_text(code)
    run(["clang++", "-std=c++17", "-O3", "-fsanitize=undefined", "-fno-sanitize-recover=all",
         "serial.cpp", "-o", "serial"], check=True, cwd=folder, timeout=30)
    answer = run([folder/"serial"], cwd=folder, stdout=PIPE, text=True, timeout=40, check=True)
    rows = answer.stdout.splitlines()
    lines = iter(rows)
    elapsed = controls(lines)
    assert next(lines, None) is None and len(rows) == 28
    print("Serialized control seconds", elapsed, "probes", tuple(int(row.split()[7]) for row in rows))


def preflight(data, index):
    trial = configuration(index)
    assert set(data) == set(trial.files)
    assert sha256(bytes.fromhex(data["wave.hex"])).hexdigest() == DIGEST
    assert "if (arm) fingerprint::screen<<<n,threads>>>" in data[UNIT]
    assert "four_gate90::passes(t)" in data["gfn_family_four_gate.cuh"]
    assert len({start for r in (8, 9) for _, start, _ in windows(r)}) == 32
    self_test()
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, body in data.items():
            (folder/name).write_text(body)
        worker = f"""
from gfn_discovery_grid_case import RUN
from gfn_family_four_wave_t4 import configuration
t = configuration(RUN)
assert t.files == {trial.files!r} and t.identity == {trial.identity!r}
assert t.build("g++-13",False) == {trial.build("g++-13", False)!r}
assert t.build("g++",False) == {trial.build("g++", False)!r}
"""
        run([sys.executable, "-B", "-E", "-S", "-c", worker], cwd=folder, timeout=10, check=True)
        (folder/"cuda_runtime.h").write_text(RUNTIME+HOST+BUILTINS)
        run(["/opt/homebrew/opt/llvm@22/bin/clang++", "-std=c++17", "-I.", "-x", "cuda",
             "--cuda-gpu-arch=sm_75", "-nocudainc", "-nocudalib", "-include", "cuda_runtime.h",
             "-fsyntax-only", UNIT], cwd=folder, check=True, timeout=30)
        serial(folder, data)
    print("Verified worker, sm_75 syntax and 14 paired controls")
