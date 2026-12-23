"""Check an uninterrupted d=538 trajectory and compare two protected exit cadences."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import sys

import gfn_t4


DRIVER = Path(__file__).name
UNIT = "gfn_discovery_match_trial.cu"
PREPARE = "gfn_discovery_match_prepare.cuh"
CONVERSION = "gfn_discovery_continuous_boundary.cuh"
HEADER = "parity_schedule.h"
HEAD = 4781
PREFIX = "2713d42ec295211a9a2cdd56072e6af1434fcdde0d12d3f4869e53ba22398e13"
COMPUTE = (
    PREPARE, HEADER, "gfn_discovery_parity_segment.cuh",
    "gfn_discovery_direct_plan.h", "gfn_discovery_direct_carry.cuh",
    "gfn_discovery_direct_ring.cuh", "gfn_discovery_direct_exit.cuh",
    "gfn_aligned_octet_dispatch.cuh", "gfn_aligned_octet_dispatch.inc",
    "gfn_parity_ring_kernel.cuh", "gfn_parity_pair_transform.cuh",
    "gfn_parity_oriented.cuh", "gfn_parity_dither_ntt.h",
    "gfn_discovery_ordinary_ntt.cuh", "gfn_discovery_ordinary_carry.cuh",
    "gfn_discovery_ordinary_compare.h", "gfn_discovery_ordinary_check.cuh",
    "gfn_discovery_ordinary_constants.h", "gfn_discovery_ordinary_weights.h",
)
CHECKPOINT = ("gfn_discovery_boundary.cuh", "gfn_discovery_boundary_tables.h", "gfn_warp_sensor.cuh")


def exponent():
    """Enclose the leading bits by outward rounding on 21 successive squares."""
    from gfn_discovery_ordinary import BASE, head, plan

    low = high = BASE
    shift = 0
    for _ in range(21):
        low *= low
        high *= high
        drop = max(0, high.bit_length() - HEAD - 128)
        low >>= drop
        high = -(-high >> drop)
        shift = 2*shift + drop
    divisor = 2*(BASE//538)**2*269**5
    scale = shift + HEAD - 332_716_830
    assert scale >= 0
    value = (low << scale)//divisor
    assert value == (high << scale)//divisor
    bits = bin(value)[2:]
    assert len(bits) == HEAD and bits.startswith(head(plan()))
    assert sha256(bits.encode()).hexdigest() == PREFIX
    assert [bits[i:i+1584].count("1") for i in range(29, HEAD, 1584)] == [799, 791, 810]
    return bits


def conversion(source):
    """Keep the checked trial operations. The connected trajectory provides the images."""
    from gfn_five_sources import _replace

    source = _replace(source, '#include "gfn_discovery_boundary_reference.h"\n', "")
    source = _replace(source, "namespace {", "namespace publication {")
    source = source[:source.index("    void seed(")] + source[source.index("    bool clean("):]
    return source[:source.index("    void audit(")] + "};\n} // namespace publication\n"


class Trial(gfn_t4.Trial):
    name = "gfn-discovery-continuous-538"
    identity = {"calibration": name, "steps": HEAD-1}
    driver = DRIVER
    window = 720
    success = "PASS CONTINUOUS PARITY"
    files = (DRIVER, gfn_t4.DRIVER, UNIT, CONVERSION, *COMPUTE, *CHECKPOINT)

    @staticmethod
    def payload():
        import gfn_discovery_boundary_t4 as boundary
        from gfn_discovery_boundary_receipt import MANIFEST as boundary_hash
        from gfn_discovery_match_t4 import manifest
        from gfn_discovery_ordinary import head, plan
        from gfn_discovery_ordinary_receipt import MANIFESTS
        from gfn_discovery_ordinary_t4 import configuration
        from gfn_five_sources import _replace

        original = configuration("four").payload()
        limits = boundary.Trial.payload()
        assert manifest(original) in MANIFESTS["four"] and manifest(limits) == boundary_hash
        data = {key: original[key] for key in COMPUTE}
        data.update({key: limits[key] for key in CHECKPOINT})
        data[DRIVER] = (gfn_t4.DIR / DRIVER).read_text()
        data[gfn_t4.DRIVER] = limits[gfn_t4.DRIVER]
        data[UNIT] = (gfn_t4.DIR / "gfn_discovery_continuous.cu").read_text()
        data[CONVERSION] = conversion(limits[boundary.UNIT])
        data[HEADER] = _replace(data[HEADER], head(plan()), exponent())
        data[PREPARE] = _replace(data[PREPARE], "sizeof(exponent_bits)==1218",
                                 f"sizeof(exponent_bits)=={HEAD+1}")
        return data

    @staticmethod
    def build(compiler, local_gmp):
        command = gfn_t4.build(compiler, local_gmp)
        start = command.index("gfn_product.cu")
        command[start:start+2] = ["-I.", "-Xptxas=-v", UNIT, "-ldl"]
        command.remove(f"-DQUARTET_ODD={gfn_t4.ODD}")
        return command


def preflight(data):
    from subprocess import run
    from tempfile import TemporaryDirectory
    from gfn_discovery_match_preflight import DECLARATIONS
    from gfn_discovery_shift_launch import CLANG, EXTRA, HOST, RUNTIME, SHUFFLE, STUB, WARP
    from gfn_dither_columns_ptx import kernel_bodies
    from gfn_discovery_continuous_receipt import check_prefix

    check_prefix(data[HEADER])
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, body in data.items():
            (folder/name).write_text(body)
        worker = (f"from {Path(DRIVER).stem} import Trial\n"
                  f"assert Trial.files == {Trial.files!r}\n"
                  f"assert Trial.identity == {Trial.identity!r}\n"
                  f"assert Trial.build('g++-13', True) == {Trial.build('g++-13', True)!r}\n")
        run([sys.executable, "-B", "-E", "-S", "-c", worker], cwd=folder, check=True, timeout=10)
        (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA+SHUFFLE+HOST+DECLARATIONS)
        (folder/"cooperative_groups.h").write_text(STUB)
        (folder/"sys").mkdir()
        (folder/"sys/random.h").write_text("#pragma once\n")
        flags = ["-isystem", "/opt/homebrew/include"]
        run([CLANG, "-std=c++17", "-I.", "-x", "cuda", "--cuda-gpu-arch=sm_75",
             "-nocudainc", "-nocudalib", "-fsyntax-only", *flags, UNIT],
            cwd=folder, check=True, timeout=30)
        kernels = list(kernel_bodies(folder, f"#include <{UNIT}>\n", *flags))
        assert len(kernels) == 20 and len({name for name, _, _ in kernels}) == 20
        for multiplier in (1, 3):
            symbol = f"_ZN11parity_ring8pipelineILi{multiplier}EEE"
            (body, ops), = [(body, ops) for name, body, ops in kernels if name.startswith(symbol)]
            assert ops["ld.global.b8"] == 4 and ops["st.global.b8"] == 1
            assert ops["ld.const.b32"] == ops["bar.sync"] == ops["bar.warp.sync"] == 1
            assert body.count("barrier.sync 1, 512;") == 2 and body.count("barrier.sync 2, 512;") == 1
            print("Pipeline", multiplier, "PTX instructions", sum(ops.values()))
        print("Worker, prefix and device checks passed. Kernel count", len(kernels))


def main():
    if not __debug__:
        raise RuntimeError("enable trial assertions")
    if "--remote" in sys.argv:
        return gfn_t4.main(Trial, __doc__)
    cli = ArgumentParser(description=__doc__, allow_abbrev=False)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--status", action="store_true")
    mode.add_argument("--verify", metavar="ATTEMPT")
    mode.add_argument("--run", action="store_true")
    args = cli.parse_args()
    if args.status:
        return gfn_t4.main(Trial, __doc__)
    from gfn_discovery_continuous_receipt import MANIFEST, verify
    from gfn_discovery_match_t4 import manifest

    if args.verify:
        return verify(args.verify)
    data, _ = gfn_t4.package(gfn_t4.supervisor(Trial))
    digest = manifest(data)
    print("Source manifest", len(data), digest)
    if args.run:
        from gfn_inverse_t4 import run_free

        gfn_t4.require(digest == MANIFEST, "unregistered continuous trial")
        Trial.payload = staticmethod(lambda: data)
        report = run_free(Trial)
        return verify(report["attempt"])
    preflight(data)


if __name__ == "__main__":
    main()
