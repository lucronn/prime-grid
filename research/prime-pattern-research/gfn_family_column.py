"""Generate and verify K, remapped direct (D), and resident column-root (S) boundaries."""

from functools import lru_cache
from hashlib import sha256
from pathlib import Path
import re
from struct import pack
from tempfile import TemporaryDirectory

from gfn_discovery_centered_pair import variant
from gfn_discovery_parity_kernel import kernel, rounded, sources
from gfn_discovery_shift_order import schedule, words
from gfn_dither_columns_ptx import kernel_bodies
from gfn_dither_device import initializer
from gfn_family_column_slots import SLOTS, assign, audit_epoch, restore
from gfn_five_sources import _replace


TABLE = kernel.dispatch.TABLE
HEADER = kernel.dispatch.HEADER
MAPPED_TABLE = "gfn_family_column.inc"
REMAPPED = "add347b9ffb9317adbeddcc07f7905ef01284a13689814da9d65f10819e6a197"

COMPACT = """
struct Compact {
    Root first[70];
    RootTwin twins[238];
};
static_assert(sizeof(Compact)==4368 && alignof(Compact)==16);
static_assert(offsetof(Bank,twins)==279712 && offsetof(Compact,twins)==560);

// Two warps cover first, eight cover twins. The source spans are disjoint.
PAIR_INLINE void copy_vector(Compact& dst, const Bank& src, int lane) {
    if (lane<35) {
#ifdef __clang__
        __builtin_memcpy(dst.first+2*lane,src.first+2*lane,16);
#else
        memcpy(dst.first+2*lane,src.first+2*lane,16);
#endif
    } else if (lane>=64 && lane<64+238) {
        dst.twins[lane-64] = src.twins[lane-64];
    }
}
"""

STORAGE = """
using pair_transform::Compact;
struct Staged {
    S column[8192];
    CarryStorage carry;
    Compact banks[2];
};
static_assert(offsetof(Staged,carry)==32768 && offsetof(Staged,banks)==45504);
static_assert(sizeof(Staged)==54240 && sizeof(Staged)<=shared_bytes);
"""

PRELOAD = """
    if (lane<640) {
        const U tag = dispatch_words[id][epochs];
        const int slot = lane/320;
        const U field = (tag>>(4*slot))&15u;
        if (field!=15)
            pair_transform::copy_vector(staged[0].banks[slot],roots[field],lane-slot*320);
    }
    __syncthreads();
"""


def transform_header(header):
    """Deduce the bank type only along the column path, keeping all signed operations."""
    header = _replace(header, "#pragma once", "#pragma once\n#include <stddef.h>\n#include <string.h>")
    header = _replace(header, "namespace detail {", COMPACT+"\nnamespace detail {")
    names = {"layer_roots", "column_pair", "layer0", "layer1", "layer2", "layer3",
             "layer21", "column_run", "column_phase"}
    pattern = re.compile(r"^(template<[^\n]+)>\n(PAIR_INLINE \S+ (\w+)\([^\n]*?)const Bank\*", re.M)
    seen = []

    def deduce(match):
        if match[3] not in names:
            return match[0]
        seen.append(match[3])
        return match[1]+", class Roots>\n"+match[2]+"const Roots*"

    header = pattern.sub(deduce, header)
    assert sorted(seen) == sorted(names), seen
    return header


def staged_dispatch(source):
    source = _replace(source, "struct Column {", STORAGE+"\nstruct Column {")
    source = _replace(source, "const Bank* bank;", "const Compact* bank;")
    source = _replace(source, "decode(U word, U* work, const Bank* roots)",
                      "decode(U word, U* work, const Compact* roots)")
    source = _replace(source, "roots+((word>>4)&15u)", "roots+((word>>2)&1u)")
    source = _replace(source, "extern __shared__ Storage storage[];", "extern __shared__ Staged staged[];")
    source = _replace(source, "    S edge_slope = 0;", PRELOAD+"    S edge_slope = 0;")
    source = _replace(source, "decode(word,work,roots)", "decode(word,work,staged[0].banks)")
    assert source.count("storage[0].column") == 2
    source = source.replace("storage[0].column", "staged[0].column")
    return _replace(source, "Storage& a = storage[1];", "Staged& a = staged[0];")


@lru_cache(maxsize=1)
def remap(table):
    original = words(table)
    rows = [assign(row) for row in original]
    clean = [audit_epoch(old, new) for old, new in zip(original, rows, strict=True)]
    assert schedule(original) == schedule(clean)
    tags = [pair[0] | ((pair[1] if len(pair)==2 else 15) << 4) for pair in SLOTS]
    columns = list(zip(*rows, tags, strict=True))
    image = b"".join(pack("<143I36x", *column) for column in columns)
    assert sha256(image).hexdigest() == REMAPPED
    assert restore(image) == rows
    return initializer(initializer(column) for column in columns)


@lru_cache(maxsize=1)
def control():
    return variant(sources(), "skipped")


def sources_for(mode):
    assert mode in ("K", "D", "S")
    data = control().copy()
    if mode != "K":
        data[TABLE] = remap(data[TABLE])
    if mode == "S":
        data[rounded.LAYOUT] = transform_header(data[rounded.LAYOUT])
        data[HEADER] = staged_dispatch(data[HEADER])
    return data


def combined():
    """Compile three pipelines against the same allocations and just two constant arrays."""
    base = sources_for("K")
    shared = sources_for("S")
    direct = _replace(base[HEADER], TABLE, MAPPED_TABLE)
    shared_text = shared[HEADER]
    begin = shared_text.index("alignas(32) static __constant__")
    end = shared_text.index("static_assert(sizeof(dispatch_words)")
    shared_text = shared_text[:begin]+"#endif\nusing remapped::dispatch_words;\n"+shared_text[end:]
    for name, text in (("remapped",direct), ("resident",shared_text)):
        start = text.index("#if defined(__CUDACC__)")
        base[HEADER] += "\nnamespace ring::"+name+" {\n"+text[start:]
    assert base[HEADER].count("static __constant__ U dispatch_words") == 2
    base[MAPPED_TABLE] = shared[TABLE]
    base[rounded.LAYOUT] = shared[rounded.LAYOUT]
    unit = base["square.cu"]
    instantiations = [line for line in unit.splitlines() if "ring::pipeline" in line]
    assert len(instantiations) == 2
    for name in ("remapped", "resident"):
        for line in instantiations:
            unit += line.replace("ring::pipeline", "ring::"+name+"::pipeline")+"\n"
    base["square.cu"] = unit
    return base


def profiles(folder, data):
    for name, source in data.items():
        (folder/name).write_text(source)
    (folder/"cuda_runtime.h").write_text(kernel.RUNTIME+kernel.WARP+kernel.EXTRA+kernel.SHUFFLE)
    (folder/"cooperative_groups.h").write_text(kernel.STUB)
    return {name: (body, ops) for name, body, ops in kernel_bodies(folder, "#include <square.cu>\n")}


def check_pipelines(kernels, *, typed=False):
    expected = {(arm, a) for arm in "KDS" for a in (1,3)}
    for name, (body, ops) in kernels.items():
        if "pipeline" not in name:
            continue
        arm = "S" if "resident" in name else "D" if "remapped" in name else "K"
        a = int(name.split("ILi")[1][0])
        expected.remove((arm, a))
        assert body.count("barrier.sync 1, 512;") == 2
        assert body.count("barrier.sync 2, 512;") == 1
        assert ops["bar.warp.sync"] == 1 and ops["shfl.sync.bfly.b32"] == 16
        assert ops["ld.global.b8"] == 4 and ops["st.global.b8"] == 1
        assert ops["ld.global.b16"] == 2 and ops["st.global.b32"] == 43
        assert ops["ld.const.b32"] == ops["bar.sync"] == 1+(arm=="S")
        assert ops["ld.global.v4.b32"]+ops["ld.shared.v4.b32"] == 30
        assert ops["ld.global.v2.b32"]+ops["ld.shared.v2.b32"] == 7
        if arm == "S":
            preload, rest = body.split("bar.sync",1)
            scalars, pairs = (2, 1) if typed else (4, 0)
            assert preload.count("ld.global.b64") == preload.count("st.shared.b64") == scalars
            assert preload.count("ld.global.v2.b64") == preload.count("st.shared.v2.b64") == pairs
            assert "ld.global.b64" not in rest and "st.shared.b64" not in rest
            assert "ld.global.v2.b64" not in rest and "st.shared.v2.b64" not in rest
            assert ops["ld.shared.v4.b32"] == 30 and ops["ld.shared.v2.b32"] == 7
            assert ops["ld.shared.b32"] == 35 and ops["ld.global.b32"] == 54
        else:
            assert ops["ld.global.v4.b32"] == 29 and ops["ld.global.v2.b32"] == 6
            assert ops["ld.shared.b32"] == 33 and ops["ld.global.b32"] == 56
        print(arm, a, "PTX sites, global and shared 16-byte load sites",
              ops.total(), ops["ld.global.v4.b32"], ops["ld.shared.v4.b32"])
    assert not expected


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the structural checks")
    with TemporaryDirectory() as tmp:
        baseline = profiles(Path(tmp), sources_for("K"))
        trial = profiles(Path(tmp), combined())
        assert len(baseline) == 7 and len(trial) == 11
        for name, (_, ops) in baseline.items():
            assert trial[name][1] == ops
        check_pipelines(trial)
