"""Link the two screened middle kernels to the deployed 142-round staged schedule."""

from contextlib import redirect_stdout
from hashlib import sha256
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_discovery_middle_reuse_t4 as middle
from gfn_discovery_middle_reuse_sass import SYMBOLS
from gfn_discovery_match_t4 import PREPARE, manifest
import gfn_family_column_confirm as confirm
from gfn_family_column_review import CONFIRM_MANIFEST
from gfn_five_sources import _replace


MIDDLE_MANIFEST = "761e444e660abb69f8f9b1ee9284acf0c83aadff1b85e9fac8b147bdc74031d6"
UNIT = middle.parent.UNIT
LINK = confirm.first.ENTRY
SUCCESS = "PASS STAGED MIDDLE"
SEED = 20261223013


def staged(text, count):
    """Redirect the resource checks, launch handles and initialization together."""
    for factor in (1, 3):
        direct = f"folded_ring::pipeline<{factor}>"
        assert text.count(direct) == count
        text = text.replace(direct, f"column_entry::s{factor}()")
    return text


def sources():
    """Combine the three-arm timing order with the independently checked lift."""
    with redirect_stdout(None):
        old = middle.Trial.payload()
        data = confirm.Trial.payload()
    assert manifest(old) == MIDDLE_MANIFEST and manifest(data) == CONFIRM_MANIFEST
    layout = "gfn_skipped_pair_transform.cuh"

    def bank(src):
        header = src[layout]
        return header[header.index("struct alignas(16) RootTwin"):header.index("static_assert((pitch")]

    assert bank(old) == bank(data)
    data[middle.HEADER] = old[middle.HEADER]
    for name in ("gfn_negate_segment.cuh", "gfn_both_segment.cuh", "gfn_skipped_segment.cuh"):
        data[name] = staged(old[name], 2)
        assert "overlapping parity buffers" in data[name]
    src = staged(old[UNIT], 3)
    reference = data[UNIT]
    for start, stop in (("struct Reference {", "template<class"),
                        ("    void verify(const Reference&", "void experiment()"),
                        ("    comparison.verify(reference);", "    check(cudaFree(k));")):
        replacement = reference[reference.index(start):reference.index(stop, reference.index(start))]
        src = src[:src.index(start)] + replacement + src[src.index(stop, src.index(start)):]
    assert src.count("column_lift::record(") == 3 and src.count("slot<3") == 1
    src = _replace(src, middle.Trial.success, SUCCESS)
    data[UNIT] = f'#include "{confirm.LIFT}"\n' + src
    data[PREPARE] = _replace(data[PREPARE], "20261222741ULL", f"{SEED}ULL")
    return {name:source for name, source in data.items() if not name.endswith(".py")}


def audit(data):
    from gfn_discovery_match_preflight import DECLARATIONS
    from gfn_discovery_middle_reference import check_header
    from gfn_discovery_shift_launch import CLANG, EXTRA, HOST, RUNTIME, SHUFFLE, STUB, WARP
    from gfn_dither_columns_ptx import kernel_bodies

    check_header(data[middle.parent.HEADER])
    funnel = """
__device__ inline unsigned __funnelshift_l(unsigned lo, unsigned hi, unsigned shift) {
    unsigned value;
    asm("shf.l.wrap.b32 %0, %1, %2, %3;" : "=r"(value) : "r"(lo), "r"(hi), "r"(shift));
    return value;
}
"""
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, source in data.items():
            (folder/name).write_text(source)
        (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA+SHUFFLE+HOST+DECLARATIONS+funnel)
        (folder/"cooperative_groups.h").write_text(STUB)
        (folder/"sys").mkdir()
        (folder/"sys/random.h").write_text("#pragma once\n")
        flags = ["-isystem", "/opt/homebrew/include"]
        profiles = {}
        for unit, count in ((UNIT, 25), (LINK, 4)):
            run([CLANG, "-std=c++17", "-I.", "-x", "cuda", "--cuda-gpu-arch=sm_75",
                 "-nocudainc", "-nocudalib", "-fsyntax-only", *flags, unit],
                cwd=folder, check=True, timeout=35)
            kernels = list(kernel_bodies(folder, f"#include <{unit}>\n", *flags))
            assert len(kernels) == count
            for key, body, ops in kernels:
                assert key not in profiles
                profiles[key] = body, ops
        for arm, count in (("K", 1901), ("N", 1966), ("B", 1962)):
            body, ops = profiles[SYMBOLS[arm]]
            assert ops.total() == count and ops["bar.sync"] == ops["bar.warp.sync"] == 2
            print(arm, count, sha256(body.encode()).hexdigest())
        for factor in (1, 3):
            (body, ops), = [v for k, v in profiles.items() if k.startswith(f"_ZN8resident8pipelineILi{factor}EEE")]
            assert ops.total() == 2590 and ops["bar.sync"] == ops["ld.const.b32"] == 2
            assert body.count("barrier.sync 1, 512;") == 2 and body.count("barrier.sync 2, 512;") == 1
            assert ops["ld.global.b8"] == 4 and ops["st.global.b8"] == 1
        print(len(profiles), "device entries, common staged columns passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable source and launch checks")
    files = sources()
    print("C++ and CUDA source manifest", manifest(files))
    audit(files)
