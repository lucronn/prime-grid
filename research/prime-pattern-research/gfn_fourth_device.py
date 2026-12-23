"""Build two fourth-power GPU layouts and replay their arithmetic on the host."""
from array import array
from contextlib import redirect_stdout
from hashlib import sha256
from itertools import batched
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_complete_screen as complete
import gfn_fourth_codegen as codegen
import gfn_fourth_partial as partial
from gfn_balanced_groups import prepare
from gfn_fourth_plan import plan
from gfn_group_seeds import RADIX, trial

ROOT = Path(__file__).resolve().parent
HEADER = "gfn_fourth_wave.cuh"


def tables(left, right):
    """Use the same small prime groups, with columns contiguous for 32 adjacent lanes."""
    graph = plan()
    with redirect_stdout(None):
        axes = trial.axes()
    assert all(list(axis[0]) == list(v) for axis, v in zip(axes, (left, right), strict=True))
    x, y = ({p for row in axis[1] for p in row} for axis in axes)
    common, private = sorted(x-{2}), sorted(y-x)
    assert x <= y and len(common)==254 and len(private)==50
    primes = common+private
    multipliers = []
    coefficients = [[] for _ in range(5)]
    biases = [[] for _ in range(5)]
    for group in batched(common, 32):
        modulus, columns, offsets, _ = prepare(group, group[0]>478)
        multipliers.extend(modulus//p % p for p in group)
        for j in range(5):
            coefficients[j].extend(columns[j]+[0]*(32-len(group)))
            biases[j].append(offsets[j])
    multipliers.extend(-pow(RADIX//16, -1, p) % p for p in private)
    offsets, residues = [], array("H")
    for p, m in zip(primes, multipliers, strict=True):
        offsets.append(len(residues))
        for k in range(p):
            n = ((k << 24)+1)*m % p
            residues.append(pow(n, -1, p) if n else 0)
    assert len(residues)==283076 and residues.count(0)==304
    metadata = array("I", primes+offsets+[(1 << 32)//p for p in primes])
    metadata.extend(pow(p, -1, 1 << 32) for p in private)
    for row in coefficients+biases:
        metadata.extend(row)
    for name in ("forward", "levels", "steps", "transforms", "terms"):
        metadata.extend(graph[name])
    metadata.extend(left)
    metadata.extend(right)
    assert len(metadata)==14343 and metadata.itemsize==4 and residues.itemsize==2
    return metadata, multipliers, residues


def common_source(serial):
    """Take the actual fixture layout, confirmation and ladder from the T4 control."""
    original = (ROOT/"gfn_progression.cu").read_text()
    wave = (ROOT/"gfn_wave.cuh").read_text()
    constants = original[original.index("constexpr U buckets"):original.index("template<bool Reverse>")]
    constants = constants.replace('#include "gfn_progression_plan.h"', "")
    constants = constants.replace("gate_detail::width", "8192")
    confirm = original[original.index("__device__ bool confirm"):original.index("__global__ void __launch_bounds__")]
    ladder = wave[wave.index("__device__ __forceinline__ Digits ladder"):]
    if serial:
        from gfn_discovery_grid_preflight import SERIAL
        prefix = SERIAL+"\n#define FOURTH_SERIAL\n"
        ladder = ladder[:ladder.index("template<bool Shallow>")]
    else:
        prefix = '#include "gfn_group_seeds.h"\n'
        ladder = wave[wave.index("struct WaveTables"):wave.index("WaveTables* upload_wave")]+ladder
    return (prefix+"namespace device {\nusing namespace progression;\n"+constants+confirm+
            ladder+'\n#include "'+HEADER+'"\n} // namespace device\n')


def device_check(folder):
    unit = common_source(False)+"""
namespace device {
template __global__ void wave_join<false>(const W*,const WaveTables*,const U*,
                                          Output*,Hit*,Fixture,Digits*);
namespace fourth {
"""
    for packed in ("false", "true"):
        for shallow in ("false", "true"):
            unit += ("template __global__ void screen<"+packed+","+shallow+
                     ">(const W*,const Tables*,Output*,Hit*,Fixture,Digits*);\n")
    unit += "}\n}\n"
    (folder/"device.cu").write_text(unit)
    records = codegen.audit(folder, "device.cu")
    assert len(records)==5
    for name, row in records.items():
        wave = "wave_join" in name
        assert row["shared"] == (30080 if wave else 32596)
        assert (row["max_threads"], row["min_blocks"]) == (416, 2)
        assert row["shuffles"] == (0 if wave else 25)
        assert not row["local"] and not any("local." in op for op in row["ops"])


def replay(folder):
    payload, _, _, left, right, _ = complete.setup()
    metadata, _, residues = tables(left, right)
    device = metadata.tobytes()+residues.tobytes()
    print("Device table bytes, SHA-256", len(device), sha256(device).hexdigest())
    controls, expected = partial.fixtures(right)
    source = (ROOT/"gfn_complete_screen.cpp").read_text()
    (folder/"matched_screen.h").write_text(source[:source.index("void benchmark(")]+"}\n")
    (folder/"reference_euler.h").write_text(complete.gate.reference().replace("__clzll", "__builtin_clzll"))
    (folder/"serial_wave.h").write_text(common_source(True))
    binary = folder/"audit"
    run(["clang++", "-std=c++17", "-Wall", "-Wextra", "-Werror", "-O3", "-isystem", folder,
         "-I", ROOT, ROOT/"gfn_fourth_replay.cpp", "-fsanitize=undefined",
         "-fno-sanitize-recover=all", "-o", binary], check=True, timeout=30)
    partial.audit(binary, payload+device+controls, expected, left, right, device=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable exact checks")
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        device_check(folder)
        replay(folder)
