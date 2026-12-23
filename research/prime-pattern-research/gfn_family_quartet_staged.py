"""Connect the mirror quartet to K columns, shared middle and the two-slot preload."""
from argparse import ArgumentParser
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_family_column as column
import gfn_family_column_host as packets
from gfn_discovery_mont_pair import FUNNEL
from gfn_discovery_parity_chain import replay as chain
from gfn_discovery_parity_extremes import setup, role, signatures
from gfn_discovery_signed_branch import variant as exterior
from gfn_dither_columns_ptx import kernel_bodies
from gfn_family_column_repeat import typed_copy
from gfn_family_quartet import (
    COMPILER, physical_records, plan, replay, rounded, scales, second, sources, variant,
)
from gfn_family_quartet_ptx import count, profile, vector_compact
from gfn_five_sources import _replace


def integrated(p):
    """Choose the actual outer and middle arithmetic in a single template."""
    raw = sources(p)
    data = variant(raw, "shared_both")
    old = exterior(raw, "skipped")[rounded.LAYOUT]
    header = data[rounded.LAYOUT]
    assert old[:old.index("inline void make_roots")] == header[:header.index("inline void make_roots")]
    start = old.index("PAIR_INLINE void split(")
    end = old.index("\n}", start)+2
    split = _replace(old[start:end], "void split(", "void outer_split(")
    marker = "template<bool Inverse, int Base, int Depth, int Group>\nPAIR_INLINE void column_pair"
    header = _replace(header, marker, split+"\n\n"+marker)
    regular = "    else split(a,b,w,q,nq,!direct && reverse,skip_forward);"
    header = _replace(header, regular,
                      "    else if constexpr (Base<512) outer_split(a,b,w,q,nq,!direct && reverse,skip_forward);\n"
                      +regular)
    marker = "template<bool Inverse, int Levels, int Base>\nPAIR_INLINE ColumnWords column_run"
    inverse = old[old.index("PAIR_INLINE U add_weighted("):old.index(marker)]
    header = _replace(header, marker, inverse+marker)
    header = _replace(header, "        return reflected_inverse<Base>(x,q,w,start);", """
        if constexpr (Base>=512) return reflected_inverse<Base>(x,q,w,start);
        x = layer3<Inverse,Base>(x,q,w,start);
        x = layer21<Base>(x,q,w,start);""")
    data[rounded.LAYOUT] = header
    return data


def resident_header(header):
    header = typed_copy(column.transform_header(header))
    if "quartet_run" in header:
        header = _replace(header,
            "template<int Base>\nPAIR_INLINE ColumnWords quartet_run(ColumnWords x, S q, const Bank* w,",
            "template<int Base, class Roots>\nPAIR_INLINE ColumnWords quartet_run(ColumnWords x, S q, const Roots* w,")
    return header


def resident(data):
    result = data.copy()
    result[rounded.LAYOUT] = resident_header(data[rounded.LAYOUT])
    result[column.TABLE] = column.remap(data[column.TABLE])
    result[column.HEADER] = column.staged_dispatch(data[column.HEADER])
    return result


def verify_packets(data):
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        packets.stage(folder)
        original = data[rounded.LAYOUT]
        staged = resident_header(original)
        for name, text in (("original", original), ("resident", staged)):
            (folder/f"{name}.cuh").write_text(text.replace("pair_transform", name))
        binary = folder/"packets"
        run([*COMPILER, "-I", folder, Path(packets.__file__).with_suffix(".cpp"),
             "-o", binary], check=True, timeout=60)
        run([binary], check=True, timeout=90)


def compile_staged(data):
    entries = {}
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        setup(folder, resident(data))
        with (folder/"cuda_runtime.h").open("a") as handle:
            handle.write(FUNNEL)
        for symbol, body, ops in kernel_bodies(folder, "#include <stdexcept>\n#include <square.cu>\n"):
            key = role(symbol)
            assert key not in entries
            entries[key] = signatures(body, ops)
            if key.startswith("pipeline"):
                assert ops["ld.const.b32"] == ops["bar.sync"] == 2
                assert ops["bar.warp.sync"] == 1 and ops["shfl.sync.bfly.b32"] == 16
                assert ops["ld.shared.v4.b32"] == 30 and ops["ld.shared.v2.b32"] == 7
                assert body.count("barrier.sync 1, 512;") == 2
                assert body.count("barrier.sync 2, 512;") == 1
            if "QUARTET_WIDE_MAD" in data[rounded.LAYOUT]:
                if key in ("forward", "pipeline1", "pipeline3", "middle"):
                    assert ops["mad.wide.s32"] >= (148 if key=="middle" else 104)
                if key == "middle":
                    assert ops["ld.global.nc.v4.s32"] == 4
    assert len(entries) == 7
    return entries


def compare(p):
    baseline = integrated(p)
    current, candidate = (compile_staged(data) for data in (baseline, vector_compact(baseline)))
    assert current.keys() == candidate.keys()
    print("Staged d", p.d, "role, sites before/after, global byte mix, same flow and shared sites")
    for key, (flow, memory, instructions) in current.items():
        other, updated, revised = candidate[key]
        if key in ("inverse", "exit1", "exit3"):
            assert current[key] == candidate[key]
            continue
        a, b = profile(count(instructions)), profile(count(revised))
        print(key, a[0], b[0], a[-1], b[-1], flow==other, a[9:12]==b[9:12])
        assert a[-1] == b[-1] and flow == other and a[9:12] == b[9:12]
        assert b[0] < a[0]
        if key.startswith("pipeline"):
            assert memory == updated


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    parser = ArgumentParser()
    parser.add_argument("mode", choices=("ptx", "packets", "square", "chain"))
    mode = parser.parse_args().mode
    if mode == "ptx":
        for field_plan in (plan(), second()):
            compare(field_plan)
    else:
        data = vector_compact(integrated(plan()))
        if mode == "packets":
            verify_packets(data)
        elif mode == "square":
            with TemporaryDirectory() as tmp:
                replay(Path(tmp), data, True, scales(True), physical_records(), True)
        else:
            with TemporaryDirectory() as tmp:
                chain(Path(tmp), data)
