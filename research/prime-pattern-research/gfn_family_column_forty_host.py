"""Replay the generated offset dispatch and signed column phases on synthetic tiles."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_family_column_host as replay
from gfn_family_column_forty import owners
from gfn_family_column_forty_native import DISPATCH, TRANSFORM, sources, variant
from gfn_five_sources import _replace


def stage(folder):
    replay.stage(folder)
    case, arm, _, original = next(sources())
    assert (case, arm) == ("484", "S")
    source = variant(original, "offset")
    # Use the generated host branches for the shuffle snapshots. Link both
    # paths to the same arithmetic and root-generation dependencies.
    layout = source[TRANSFORM].replace("folded_transform", "resident")
    layout = layout.replace("parity_oriented", "oriented").replace("parity_ntt", "dither_ntt")
    layout = _replace(layout, "gfn_parity_dither_ntt.h", "gfn_dither_ntt.h")
    (folder/"resident.cuh").write_text("#define COLUMN_KERNELS\n"+layout+"\n#undef COLUMN_KERNELS\n")

    header = source[DISPATCH].split("namespace resident {")[1].replace("folded_transform", "resident")
    types = header[header.index("struct Staged {"):header.index("struct Column {")]
    types_file = folder/"S.hpp"
    prefix = types_file.read_text().split("struct Staged {")[0]
    types_file.write_text(prefix+types+"\n#undef OCTET_INLINE\n}\n")
    lane = header[header.index("const int lane = physical"):].split(";", 1)[0]
    (folder/"lane.inc").write_text(lane+";\n")
    expected = []
    for block in range(40):
        field, side, inverse, quarter = owners(block)
        column = 8*quarter if quarter is not None else -1
        expected.append(f"{{{field}, {16*side}, {int(inverse)}, {column}}},")
    (folder/"owners.inc").write_text("\n".join(expected)+"\n")

    # Keep both address expressions and all lane tests. Register each packet
    # instead of executing its arithmetic at this point.
    schedule = header[header.index("    const int field ="):header.index("        } else if (e>0")]
    schedule = _replace(schedule, "Staged& a = staged[0];", "Staged& a = staged[id];")
    schedule = _replace(schedule, "resident::copy_vector(a.bank,roots[field],lane);",
                        "copy(field, a, lane);")
    for statement in ("__syncthreads();", "S edge_slope = 0;", "#pragma unroll 1", "if (e) grid.sync();"):
        schedule = _replace(schedule, statement, "")
    for inverse, action in (("true", 2), ("false", 1)):
        schedule = _replace(schedule, f"column<{inverse}>({{addr,&a.bank,{action}}},a.column,lane);",
                            f"record({inverse}, addr, a, e, lane, 16);")
    schedule = _replace(schedule, "narrow(work +", "record(true, work +")
    schedule = _replace(schedule, ",a,lane-512);", ",a,e,lane-512,8);")
    (folder/"schedule.inc").write_text(schedule+"        }\n    }\n")

    reference = Path(replay.__file__).with_suffix(".cpp").read_text()
    phases = reference[reference.index("template<bool Before,"):reference.index("template<bool Inverse>\nvoid compare")]
    phases = _replace(phases, "resident::detail::column_phase", "resident::detail::mapped_phase")
    phases = phases.replace("class Bank>", "class Bank, class Scratch>").replace("S* scratch", "Scratch* scratch")
    (folder/"phases.inc").write_text(phases)
    samples = reference[reference.index("template<int A>\nvoid replay"):reference.index("template<bool Inverse>\nvoid controls")]
    (folder/"samples.inc").write_text(samples)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable verification assertions")
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        stage(folder)
        run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
             "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder,
             Path(__file__).with_suffix(".cpp"), "-o", folder/"check"], check=True, timeout=60)
        run([folder/"check"], check=True, timeout=90)
