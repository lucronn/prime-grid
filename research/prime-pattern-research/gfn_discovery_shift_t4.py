"""Compare matched complete shifted squares on one supervised free T4."""

from hashlib import sha256
import json
from pathlib import Path
import sys

import gfn_t4


DRIVER = Path(__file__).name
UNIT = "gfn_discovery_shift_trial.cu"
SEGMENT = "gfn_discovery_shift_segment.cuh"
SENSOR = "gfn_warp_sensor.cuh"


def exponent_head(s, n):
    """Enclose the first 1,217 bits of S^(n-2) with a common binary scale."""
    lo = hi = 1
    for bit in bin(n-2)[2:]:
        multiplier = s if bit == "1" else 1
        lo = lo*lo*multiplier
        hi = hi*hi*multiplier
        trim = max(0, hi.bit_length()-1440)
        lo >>= trim
        hi = -(-hi >> trim)
    drop = lo.bit_length()-1217
    assert drop > 0 and lo >> drop == hi >> drop
    bits = bin(lo >> drop)[2:]
    assert len(bits) == 1217 and int(bits[:29], 2) == 0x1AE8B74B and bits[29:].count("1") == 590
    return bits


def schedule():
    from gfn_discovery_direct_gain import FIXED, HIGH, N
    from gfn_discovery_direct_kernel import CASES
    from gfn_discovery_direct_ramp import constants
    from gfn_discovery_direct_short import ShortPlan

    # Share the independently tested closed-form second convolution.
    ramp = (gfn_t4.DIR/"gfn_discovery_direct_ramp.cpp").read_text()
    oracle = ramp[ramp.index("I ramp("):ramp.index("I first_digit(")]
    plan = ShortPlan(HIGH, 1, raw=True)
    witness = [-3*HIGH*plan.scale[plan.primes.index(q)] % q for q in CASES[HIGH][0]+FIXED]
    return (f'constexpr char exponent_bits[] = "{exponent_head(HIGH, N)}";\n'
            + "constexpr U witness[] = {"+",".join(map(str, witness))+"};\n"
            + constants(plan) + oracle)


class Trial(gfn_t4.Trial):
    name = "gfn-discovery-shift-high"
    driver = DRIVER
    identity = {"calibration": name}
    window = 180
    success = "PASS SHIFT CHAIN"
    needs_gmp = False
    files = (DRIVER, gfn_t4.DRIVER, UNIT, SEGMENT, SENSOR, "shift_schedule.h",
             "gfn_aligned_octet_dispatch.cuh", "gfn_pair_transform.cuh", "gfn_oriented.cuh",
             "gfn_aligned_octet_dispatch.inc", "gfn_dither_ntt.h", "gfn_discovery_direct_ring.cuh",
             "gfn_discovery_direct_carry.cuh", "gfn_discovery_direct_exit.cuh",
             "gfn_discovery_direct_plan.h", "gfn_ring_kernel.cuh")

    @classmethod
    def payload(cls):
        from gfn_discovery_shift_slice import sources

        data = sources("high")
        del data["square.cu"]
        for name in (DRIVER, gfn_t4.DRIVER, UNIT, SEGMENT, SENSOR):
            data[name] = (gfn_t4.DIR/name).read_text()
        data["shift_schedule.h"] = schedule()
        return data

    @staticmethod
    def build(compiler, local_gmp):
        gfn_t4.require(compiler in gfn_t4.COMPILERS and not local_gmp, "unexpected compiler")
        return ["nvcc", "-ccbin", compiler, "-std=c++17", "-O3", "-I.", "-arch=sm_75",
                "-Xptxas=-v", "-o", "check", UNIT, "-ldl"]


def preflight():
    from subprocess import run
    from tempfile import TemporaryDirectory

    from gfn_discovery_shift_launch import CLANG, EXTRA, HOST, RUNTIME, SHUFFLE, STUB, WARP

    data, _ = gfn_t4.package(gfn_t4.supervisor(Trial))
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, body in data.items():
            (folder/name).write_text(body)
        (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA+SHUFFLE+HOST)
        (folder/"cooperative_groups.h").write_text(STUB)
        run([CLANG, "-std=c++17", "-I.", "-x", "cuda", "--cuda-gpu-arch=sm_75",
             "-nocudainc", "-nocudalib", "-fsyntax-only", UNIT], cwd=folder, check=True, timeout=30)
        hashes = gfn_t4.sources(folder, Trial.files)
        print("Source manifest", sha256(json.dumps(hashes, sort_keys=True).encode()).hexdigest())


if __name__ == "__main__":
    args = sys.argv[1:]
    if args == ["--run"]:
        from gfn_inverse_t4 import run_free

        run_free(Trial)
    elif not args:
        preflight()
    else:
        gfn_t4.require(not any("--run".startswith(arg) for arg in args if arg.startswith("--")),
                       "use --run alone for the supervised free trial")
        gfn_t4.main(Trial, __doc__)
