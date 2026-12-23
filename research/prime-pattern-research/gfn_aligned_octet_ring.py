"""Compare shared and warp-carried sources in the five-factor cooperative pipeline."""

from collections import Counter
from itertools import islice
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from gfn_aligned_octet_carry import FiveField
from gfn_aligned_octet_kernel import (KERNEL as CARRY, PLAN, ROOT, generate, plan_text,
                                       survivor_examples, vector_transfer)
from gfn_aligned_octet_shift import source
from gfn_aligned_octet_transform import arithmetic, rounded
from gfn_dither_columns_ptx import kernel_bodies
from gfn_five_sources import _replace
from gfn_grid_t4 import CASES
from gfn_ring_arithmetic import SHUFFLE, exchange, stage
from gfn_ring_banks import EXTRA, KERNEL, RUNTIME, STUB, UNIT, WARP, configuration
from gfn_ring_t4 import carry, columns
from gfn_scale_projection_ring import slim


def rows(code):
    """Adapt the 33-slot row to the 32-bit warp slope."""
    code = _replace(code, """// Positions 0..511 carry intra-warp values. Each row end goes into
// one of two additional banks, alternated after the grid barrier.""",
                    "// Each warp owns 33 slots. Alternate the two endpoints.")
    code = _replace(code, "entries = threads+2*warps", "entries = threads+warps")
    code = _replace(code, "threads+warps+lane/2", "33*(lane/2)")
    code = _replace(code, """    const int edge = threads+(t&1)*warps+warp;
    const int out = col == 31 ? edge : lane;
    const int prior = col == 0 ? (edge^warps) : lane-1;""", """    const int base = lane+warp;
    const int swap = (t&1)*32;
    const int out = base+1-(col==31 ? swap : 0);
    const int prior = base+(col==0 ? swap : 0);""")
    return _replace(code, "save_z(a,out,z);\n    __syncthreads();",
                    "save_z(a,out,z);\n    __syncwarp(0xffffffffu);")


def presign(code, forward):
    """Replace the two hot wrap checks by one signed bootstrap record."""
    code = _replace(code, "            const auto z = ", "            auto z = ")
    negate = """
                #pragma unroll
                for (int j=0; j<6; ++j) z.source[j] = -z.source[j];""" if forward else ""
    code = _replace(code, "save_slope(a,width+lane/2,s);", """Slope initial = s;
            if (row == 0) {
                initial.hi = -initial.hi;
                #pragma unroll
                for (int j=0; j<fields; ++j) z.z[j] = -z.z[j];""" + negate + """
            }
            save_slope(a,width+lane/2,initial);""")
    code = _replace(code, "(x,prev,index,draws[index]);", "(x,prev,1,draws[index]);")
    return _replace(code, "z,previous,current,plane,index,local);",
                    "z,previous,current,plane,1,local);")


def ring(shared, *, signed=True, row=True, original=None):
    """shared=None for local restoration. Otherwise shuffle 6-shared sources."""
    forward = shared is not None
    assert not forward or shared in (0, 1, 3, 4)
    code = original or exchange(slim((ROOT / KERNEL).read_text(), False))
    if signed:
        code = presign(code, forward)
    if row:
        code = rows(code)
    entries = 528 if row else 544
    storage = 48 + 11*entries
    if forward:
        tail = 6-shared
        storage += shared*entries + tail*16
        extra = f"\n    S seeds[{tail}][warps];"
        if shared:
            extra += f"\n    S source[{shared}][entries];"
            put = "for (int j=0; j<fields; ++j) a.words[j][p] = z.z[j];"
            code = _replace(code, put, put + f"""
    #pragma unroll
    for (int j=0; j<{shared}; ++j) a.source[j][p] = z.source[j];""")
        code = _replace(code, "S words[fields][entries];", "S words[fields][entries];"+extra)
        code = _replace(code, "save_z(a,edge,z);", f"""save_z(a,edge,z);
            #pragma unroll
            for (int j=0; j<{tail}; ++j) a.seeds[j][lane/2] = z.source[j+{shared}];""")
        code = _replace(code, "S& edge_slope)", f"S& edge_slope, S (&saved)[{tail}])")
        code = _replace(code, "    S edge_slope = 0;", f"    S edge_slope = 0;\n    S saved[{tail}] = {{}};")
        seed = "edge_slope = a.carry.hi[width+threadIdx.x/width];"
        code = _replace(code, seed, seed + f"""
                #pragma unroll
                for (int j=0; j<{tail}; ++j) saved[j] = a.carry.seeds[j][threadIdx.x/width];""")
        code = _replace(code, "first_row,t,edge_slope);", "first_row,t,edge_slope,saved);")
        get = "for (int j=0; j<fields; ++j) previous.z[j] = a.words[j][prior];"
        shared_get = f"""
    #pragma unroll
    for (int j=0; j<{shared}; ++j) previous.source[j] = a.source[j][prior];""" if shared else ""
        code = _replace(code, get, get + shared_get + f"""
    #pragma unroll
    for (int j=0; j<{tail}; ++j) {{
        const S word = z.source[j+{shared}];
        const S send_word = col == 31 ? saved[j] : word;
        previous.source[j+{shared}] = __shfl_sync(0xffffffffu,send_word,(col+31)&31);
        saved[j] = word;
    }}""")
    assert storage <= 8192
    return _replace(code, "sizeof(CarryStorage) == 24128", f"sizeof(CarryStorage) == {4*storage}")


def pack(code, shared):
    """Use the same aligned vector partition as the ordinary two-halo path."""
    count = shared or 0
    records = vector_transfer(generate("forward" if count else "local"), count > 0,
                              source_count=count)
    group = records[records.index("    struct alignas(16) Record0"):records.index("    emit<Multiplier>")]
    types, members, stores, loads = [], [], [], []
    for line in group.splitlines():
        if "struct alignas" in line:
            types.append(line.strip())
        elif "__shared__ Record" in line:
            members.append(line.replace("__shared__ ", "").replace("[threads]", "[entries]"))
        elif "[lane] = Record" in line:
            stores.append(line.replace("slot", "a.slot").replace("[lane]", "[p]"))
        elif "[previous]" in line or "prev." in line:
            loads.append(line.replace("slot", "a.slot").replace("[previous]", "[prior]")
                         .replace("prev.", "previous."))
    assert len(types) == len(members) == len(stores)
    assert len(loads) == len(types)+11+count
    code = _replace(code, "struct CarryStorage {", "\n".join(types)+"\n\nstruct CarryStorage {")
    code = _replace(code, "    S words[fields][entries];", "\n".join(members))
    if count:
        code = _replace(code, f"    S source[{count}][entries];\n", "")
    start = code.index("    #pragma unroll", code.index("void save_z("))
    end = code.index("\n}", start)
    code = code[:start]+"\n".join(stores)+code[end:]
    start = code.index("    #pragma unroll", code.index("    Quotient previous;"))
    last = " = a.source[j][prior];" if count else " = a.words[j][prior];"
    end = code.index(last, start)+len(last)
    return code[:start]+"\n".join(loads)+code[end:]


def marker(code):
    start = "    const int warp = lane/32;"
    stop = "}\n\ntemplate<int A>\n__global__ void"
    code = _replace(code, start, '    asm volatile("// regular begin" ::: "memory");\n'+start)
    return _replace(code, stop, '    asm volatile("// regular end" ::: "memory");\n'+stop)


def prepare(folder, plans, forward):
    mode = "forward" if forward else "local"
    (folder / PLAN).write_text("".join(plan_text(p, mode) for p in plans))
    (folder / CARRY).write_text(carry(vector_transfer(generate(mode), forward, source_count=6)))
    (folder / rounded.LAYOUT).write_text(columns(source(False)))
    (folder / rounded.ARITHMETIC).write_text(arithmetic(plans[0].fields))


def shared_widths(instructions, direction):
    counts = Counter()
    for op, n in instructions.items():
        if op.startswith(direction+".shared."):
            assert op.endswith(("b32", "s32"))
            counts[4 if ".v4." in op else 2 if ".v2." in op else 1] += n
    return counts


def inspect(folder, label, code, expected_shuffles, flags=()):
    (folder / KERNEL).write_text(marker(code))
    records = {}
    for name, body, ops in kernel_bodies(folder, UNIT, *flags):
        if not name.startswith("_ZN4ring8pipelineILi"):
            continue
        a = int(name.split("ILi")[1][0])
        assert body.count("// regular begin") == body.count("// regular end") == 1
        hot = body.split("// regular begin")[1].split("// regular end")[0]
        instructions = Counter(re.findall(r"^\s*(?:@!?%p\d+\s+)?([a-z][\w.]+)\b", hot, re.M))
        assert instructions["shfl.sync.idx.b32"] == ops["shfl.sync.idx.b32"] == expected_shuffles
        assert instructions["bar.sync"] + instructions["bar.warp.sync"] == 1
        assert ops["bar.sync"] + ops["bar.warp.sync"] == 7
        assert instructions["st.global.b32"] == 11
        reads = shared_widths(instructions, "ld")
        assert reads == shared_widths(instructions, "st")
        expected_words = 11 if expected_shuffles == 1 else 18-expected_shuffles
        assert sum(w*n for w, n in reads.items()) == expected_words
        records[a] = sum(instructions.values()), sum(ops.values())
    assert records.keys() == {1, 3}
    print(label, "regular, total", *[records[a] for a in (1, 3)], "shared per direction", dict(reads))
    return records


def control(folder):
    trial = configuration("four")
    data = trial.payload()
    shift, d, _ = CASES["four"]
    stage(data, d, shift)
    for name, text in data.items():
        if name.endswith((".h", ".cuh")):
            (folder / name).write_text(text)
    flags = [flag for flag in trial.build("g++-13", False) if flag.startswith("-D")]
    reference = data[KERNEL]
    inspect(folder, "old-original", reference, 1, flags)
    packed = pack(ring(None, original=reference), None)
    return inspect(folder, "old-packed", packed, 1, flags)


def study(folder):
    (folder / "cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA+SHUFFLE)
    (folder / "cooperative_groups.h").write_text(STUB)
    old = control(folder)
    for group, denominator in islice(survivor_examples(), 2):
        plans = [FiveField(group, denominator, a) for a in (1, 3)]
        prepare(folder, plans, False)
        inspect(folder, "local-original", ring(None, row=False, signed=False), 1)
        inspect(folder, "local-row", ring(None, signed=False), 1)
        local = inspect(folder, "local-signed", ring(None), 1)
        base = inspect(folder, "local-packed", pack(ring(None), None), 1)
        assert all(max(base[a][0], local[a][0]) < old[a][0] for a in base)
        prepare(folder, plans, True)
        results = {}
        for count in (0, 4, 1, 3):
            candidate = ring(count)
            if count in (0, 4):
                inspect(folder, f"scalar-{count}", candidate, 7-count)
            results[count] = inspect(folder, f"packed-{count}", pack(candidate, count), 7-count)
        for a in base:
            best = min(results, key=lambda k: (results[k][a][0], -k))
            assert best == 1 and results[best][a][0] < min(base[a][0], local[a][0])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    with TemporaryDirectory() as temp:
        study(Path(temp))
