"""Preflight the 130-epoch boundary against K on identical d=484 intervals."""

from contextlib import redirect_stdout
from pathlib import Path
import sys

import gfn_discovery_joint_t4 as joint
from gfn_discovery_joint_t4 import parent, skipped
import gfn_t4


DRIVER = Path(__file__).name
PARENT = joint.configuration(484)
HEADER = "gfn_narrow_dispatch.cuh"
TABLE = "gfn_narrow_dispatch.inc"
SEGMENT = "gfn_narrow_segment.cuh"
ORDERS = ("KR", "RK", "KR", "RK", "RK", "KR", "KR", "RK")


def integrate(data):
    """Share the old table with warm-up. Use K's exact kernels outside the pipeline."""
    from gfn_discovery_match_t4 import isolate
    from gfn_discovery_parity_kernel import rounded
    from gfn_discovery_resident_t4 import comparison, Trial as Earlier
    import gfn_discovery_split as study
    from gfn_five_sources import _replace

    def folded(text):
        return skipped.isolate(isolate(text))

    base = study.sources()
    generated = study.split(base, "late")
    control = skipped.KERNELS[study.HEADER]
    assert data[control] == folded(base[study.HEADER])
    assert data[study.HEADER] == isolate(base[study.HEADER])
    assert data[study.TABLE] == base[study.TABLE]
    assert data[skipped.KERNELS[study.kernel.RING]] == folded(generated[study.kernel.RING])
    assert data[skipped.KERNELS[skipped.TRANSFORM]] == folded(generated[rounded.LAYOUT])

    # Three separately declared 24,320-byte tables exceed constant capacity.
    # The warm-up kernel loads the same table as K, including padding.
    code = data[control]
    start = code.index("#if defined(__CUDACC__)")
    end = code.index("static_assert(sizeof(dispatch_words)==24320);")
    data[control] = code[:start]+"""#define OCTET_INLINE __device__ __forceinline__
using parity_ring::dispatch_words;
"""+code[end:]
    code = folded(generated[study.HEADER]).replace("namespace folded_ring", "namespace narrow_ring")
    dependencies = ("U", "S", "Storage", "CarryStorage", "Bank", "blocks", "threads", "fields",
                    "width", "plane", "tiles", "warps", "initialize", "advance")
    imports = "\n".join(f"using folded_ring::{name};" for name in dependencies)
    code = _replace(code, "namespace narrow_ring {", "namespace narrow_ring {\n"+imports)
    data[HEADER] = _replace(code, study.TABLE, TABLE)
    data[TABLE] = generated[study.TABLE]

    segment = data["gfn_skipped_segment.cuh"]
    segment = _replace(segment, "#include <gfn_skipped_ring_kernel.cuh>", f"#include <{HEADER}>")
    segment = segment.replace("folded_segment", "narrow_segment")
    data[SEGMENT] = segment.replace("folded_ring::", "narrow_ring::")
    assert data[SEGMENT].count("narrow_ring::pipeline<") == 4
    assert ORDERS == tuple(Earlier.identity["order"])
    unit = comparison(data[parent.UNIT])
    unit = _replace(unit, "resident::rows", "narrow_ring::block_threads")
    unit = _replace(unit, "resident boundary", "130-epoch boundary")
    unit = unit.replace("resident_segment", "narrow_segment").replace("resident::", "narrow_ring::")
    data[parent.UNIT] = _replace(unit, Earlier.success, Trial.success)


class Trial(PARENT):
    name = "gfn-discovery-split-484"
    identity = dict(calibration=name, multiplier=484, steps=6364, scored_steps=19008,
                    order=list(ORDERS), epochs=[142, 130])
    driver = DRIVER
    files = (*PARENT.files, DRIVER, HEADER, TABLE, SEGMENT)
    window = 660
    success = "PASS SPLIT BOUNDARY"

    @staticmethod
    def payload():
        from gfn_discovery_match_t4 import manifest
        from gfn_discovery_resident_t4 import SIGNED_MANIFEST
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
            for stem in ("parity", "folded", "narrow"):
                symbol = f"_ZN11{stem}_ring8pipelineILi{factor}EEE"
                (body, ops), = [(b, o) for name, b, o in kernels if name.startswith(symbol)]
                assert ops["ld.global.b8"] == 4 and ops["st.global.b8"] == 1
                assert ops["ld.const.b32"] == ops["bar.sync"] == ops["bar.warp.sync"] == 1
                assert body.count("barrier.sync 1, 512;") == 2
                assert body.count("barrier.sync 2, 512;") == 1
                assert body.count("barrier.sync 3, 256;") == int(stem == "narrow")
                table = "narrow_ring" if stem == "narrow" else "parity_ring"
                assert table+"L14dispatch_words" in body
                print(stem, factor, "PTX instructions", ops.total())
        print("Worker, exponent and device entries passed", len(kernels))


def registers(build):
    """Check the shared transform and exits with each 1,024-thread pipeline."""
    from gfn_discovery_signed_middle_receipt import transform_registers

    alternate = build.replace("folded_ring", "unused_ring").replace("narrow_ring", "folded_ring")
    return {"K": transform_registers(build, "folded"), "R": transform_registers(alternate, "folded")}


def assess(report):
    from gfn_discovery_signed_middle_receipt import read, assess_rows, SCORED

    parsed = read(report, orders=ORDERS, success=Trial.success, registers=registers)
    rows, costs, _, _ = parsed
    totals = {a: sum(rows[i, a][1]+sum(costs[i, a]) for i in SCORED) for a in "KR"}
    print("Host ms including redraw, publish and restore", totals)
    return assess_rows(*parsed, orders=ORDERS)["R"]


def self_test():
    from decimal import Decimal as D
    import gfn_discovery_resident_receipt as earlier

    assert earlier.ORDERS == ORDERS
    sample = earlier.fixture()
    build = sample["build_stderr"].replace("8resident8pipeline", "11narrow_ring8pipeline")
    log = sample["trial"].replace(earlier.SUCCESS, Trial.success)
    for regs in ("127", "128"):
        build = build.replace(f"Used {regs} registers", "Used 64 registers")
        log = log.replace(f" {regs} 65536", " 64 65536")
    sample.update(trial=log, build_stderr=build)
    common, extra = build.split("Function properties for _ZN11narrow_ring", 1)
    prefix = common+"Function properties for _ZN11narrow_ring"
    broken = []
    for old, new in (("ILi3", "ILi1"), ("16folded_transform", "16narrow_transform"),
                     ("0 bytes spill stores", "4 bytes spill stores"),
                     ("0 bytes spill loads", "4 bytes spill loads"), ("0 bytes stack", "4 bytes stack"),
                     ("0 bytes smem", "4 bytes smem")):
        assert old in extra
        broken.append(dict(build_stderr=prefix+extra.replace(old, new, 1)))
    broken.append(dict(build_stderr=prefix+extra.replace("Used 64", "Used 65"),
                       trial=log.replace("R 1 64", "R 1 65").replace("R 3 64", "R 3 65")))
    for old, new in (("KERNEL R 1 64", "KERNEL R 1 63"), ("KERNEL R 3 64 65536 1", "KERNEL R 3 64 65536 2"),
                     ("MATCH 4 4780", "MATCH 4 4781"), ("TIMED 3 R", "TIMED 3 K"),
                     ("RESTART 3", "RESTART 4"), ("1584 812", "1584 813"),
                     ("VERIFIED 6 6364", "VERIFIED 6 6363"), (Trial.success, earlier.SUCCESS)):
        assert old in log
        broken.append(dict(trial=log.replace(old, new, 1)))
    with redirect_stdout(None):
        assert assess(sample)[:2] == (True, D(".995"))
        for change in broken:
            try:
                assess(dict(sample, **change))
            except ValueError:
                continue
            raise AssertionError("accepted damaged split receipt")
        assert not assess(dict(sample, trial=log.replace("SENSOR 2 0 855 75", "SENSOR 2 0 855 73")))[0]
        assert not assess(dict(sample, trial=log.replace("5970.000000", "6000.000000")))[0]
    print("Synthetic timing and temperature controls passed. Rejected damaged receipts", len(broken))


if __name__ == "__main__":
    gfn_t4.require(__debug__, "enable split checks")
    if "--remote" in sys.argv:
        gfn_t4.main(Trial, __doc__)
    else:
        from gfn_discovery_match_t4 import manifest

        gfn_t4.require(len(sys.argv) == 1, "expected an offline preflight")
        data, _ = gfn_t4.package(gfn_t4.supervisor(Trial))
        print("Source manifest", len(data), manifest(data))
        preflight(data)
        self_test()
