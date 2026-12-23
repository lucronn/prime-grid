"""Matched SM75 virtual work of three interior transform phases, excluding carry.

Use one thread per 16 words in each phase. The interior image has both
outside and inside images in 32-wide tiles. Model contiguous field groups
with pointer offsets at launch, or the literal runtime field tests.
"""
from collections import Counter
from pathlib import Path
import re
from tempfile import TemporaryDirectory

import gfn_aligned_octet_tiles as tiles
import gfn_discovery_five_exchange_native as native
from gfn_discovery_even_one import one_plan
from gfn_discovery_five_exchange import Exchange, FIXED, N, R, first, second
from gfn_discovery_float_carry_work import branch, parse, pressure
from gfn_dither_columns_ptx import kernel_bodies
from gfn_five_sources import _replace
from gfn_skip_layers import EXTRA, RUNTIME, WARP, arithmetic, rounded

PHASES = ("forward", "middle", "inverse")
PITCH = 32
PLANE = 512*PITCH
COLUMN = """    const int base = ((blockIdx.x/2)*fields+field)*16384+(blockIdx.x%2)*16+lane%16;
    const int outside = base+(outer/16)*32;
    const int inside = base+(lane/16)*32;"""


def interior(source):
    """Map a physical field's row*4096+column to tile, field, row, column%32."""
    code = _replace(source, tiles.ORIGINAL, COLUMN)
    assert code.count("*32*4096") == 44
    code = code.replace("*32*4096", "*32*32")
    code = _replace(code, "    const int pos = field*size+physical*4096+outer_lane(lane);",
                    tiles.MIDDLE)
    for direction in ("forward", "inverse"):
        prefix = f"data[pos+(i^{direction}_mask(row))*"
        code = _replace(code, prefix+"256]", prefix+"(8*fields*16384)]")
    code = tiles.grouped(code, tiles.SIGNED)
    assert code.count("<<<dim3(256,fields),512>>>") == 2
    assert code.count("<<<dim3(512,fields),256>>>") == 1
    assert 256*512 == N//16 and N == 128*PLANE
    return code


def ordinary():
    """Use two roots per boundary in the control and specialized T banks."""
    source = native.split.wings.sources("wings", "one")[rounded.LAYOUT]
    start = source.index("    U a;\n    switch (q) {")
    end = source.index("    static_assert(single_capacity", start)
    source = source[:start]+"    const U a = 1;\n"+source[end:]
    source = _replace(source, "a = oriented::times(sum,last.a,q);",
                      "a = S(U(sum)+U(((sum>>29)+1)>>1)*U(nq));")
    return interior(source)


def field_group(source, runtime, uniform):
    """Compile just the S path or dispatch on q in a shared kernel."""
    if not runtime:
        assert source.count("q>=S(first_min)") == 3+int(uniform)
        source = source.replace("q>=S(first_min)", "true")
    if not uniform:
        # All 8 copies of each input root coincide. Reuse the same two
        # slots as the ordinary bank and leave the lane-dependent join alone.
        assert "static_assert(single_capacity-104 >= head+2);" in source
        sign = "const U sign_root = h ? q-powers[1] : powers[1];"
        source = _replace(source, sign, sign+"\n        bank->first[head+h] = oriented::encode(sign_root,q);")
        source = _replace(source, "table->front[start-1].b", "table->first[head+start-1]")
        call = "column_run<false,1,1>(x,q,table,"
        full = call+"1+8*(first-2)+(lane&7));"
        assert source.count(full) == 2
        source = source.replace(full, call+"first-1);")
    return source


def visited(code, labels, divide):
    """Each PTX branch in the generic kernels must depend only on the field."""
    predicates = {}
    ops = Counter()
    pc = 0
    while pc < len(code):
        line = code[pc]
        part = line.split()
        ops[part[1] if line.startswith("@") else part[0]] += 1
        if line.startswith("setp."):
            op, dest, _, value = part
            if op == "setp.lt.s32" and value == str(min(FIXED)):
                predicates[dest[:-1]] = not divide
            elif op == "setp.gt.s32" and value == str(min(FIXED)-1):
                predicates[dest[:-1]] = divide
            else:
                predicates.pop(dest[:-1], None)
        jump = branch(line)
        if jump is not None:
            assert labels[jump] > pc
            if not line.startswith("@") or predicates[part[0].lstrip("@!")] != line.startswith("@!"):
                pc = labels[jump]
                continue
        pc += 1
    assert code[-1] == "ret" and ops["ret"] == 1
    return ops


def compile_phases(folder, source, generic):
    (folder/rounded.LAYOUT).write_text(source)
    paths = {}
    peaks = {}
    for name, body, all_ops in kernel_bodies(folder, "#include <gfn_pair_transform.cuh>\n"):
        phase = "middle" if "middle" in name else ("inverse" if "ILb1E" in name else "forward")
        assert phase not in paths
        code, labels = parse(body, all_ops)
        peaks[phase] = pressure(code, labels)
        if generic:
            paths[phase] = [visited(code, labels, group) for group in (True, False)]
        else:
            assert not labels and not any(s.startswith("@") or "bra" in s for s in code)
            assert visited(code, labels, False) == all_ops
            paths[phase] = [all_ops]
    assert set(paths) == set(PHASES)
    return [tuple(paths[phase][i] for phase in PHASES) for i in range(1+int(generic))], tuple(
        peaks[phase] for phase in PHASES)


def global_bytes(ops, name):
    total = 0
    for op, count in ops.items():
        if op.startswith(name+".global."):
            spec = re.fullmatch(name+r"\.global\.(?:v(\d+)\.)?[bsu](\d+)", op)
            assert spec, op
            total += int(spec[1] or 1)*int(spec[2])//8*count
    return total


def same_traffic(ref, path, divide, uniform, runtime):
    for i, (base, ops) in enumerate(zip(ref, path, strict=True)):
        for op in ops.keys() | base.keys():
            if op.startswith(("ld.shared.", "st.", "bar.", "shfl.")):
                assert ops[op] == base[op], op
        assert global_bytes(ops, "st") == 16*4
        # The middle adds two compressed correction quotients, the final join
        # adds one encoded root, and split-side preweight adds another root.
        delta = global_bytes(ops, "ld")-global_bytes(base, "ld")
        # Clang hoists the last.a load before the runtime field test.
        expect = (8*int(uniform), 8, 8)[i] if divide else (0, 0, 8*int(runtime))[i]
        assert delta == expect, (PHASES[i], delta, expect)


def check_scales(plan):
    original = {484: first, 538: second}[plan.d]()
    control = one_plan(original, 15)
    assert original.radix == plan.base
    assert set(q for q, *_ in control.fields) == set(plan.fields)
    for q, den, target, scale in control.fields:
        assert ((N//8)*scale**2*den-target*R) % q == 0
    assert tuple(plan.fields[:5]) == tuple(FIXED)
    assert all(q < min(FIXED) for q in plan.fields[5:])


def compare(folder, plan, runtime_header=RUNTIME, *, phase_paths=None):
    """Return opcode histograms per 16 coordinates for all eleven fields."""
    check_scales(plan)
    (folder/"cuda_runtime.h").write_text(runtime_header+WARP+EXTRA)
    (folder/rounded.ARITHMETIC).write_text(arithmetic(plan.fields))
    output = interior(native.layout(plan, True))
    uniform = interior(native.layout(plan, True, uniform=True))
    # The control absorbs its scales in the stored planes. Specialized T
    # uses the same ordinary code and its own compact root bank, with the
    # data pointer advanced by five planes and the full eleven-field stride.
    control = ordinary()
    ref_paths, peak = compile_phases(folder, control, False)
    ref, = ref_paths
    if phase_paths is not None:
        phase_paths["control"] = (ref, ref)
    print("Control thread sites, virtual peak by phase", [p.total() for p in ref], peak)
    totals = {"control": Counter({op: 11*n for op, n in sum(ref, Counter()).items()})}
    for mode, source in (("output", output), ("uniform", uniform)):
        for runtime in (False, True):
            key = ("runtime_" if runtime else "") + mode
            split = mode == "uniform"
            code = field_group(source, runtime, split)
            paths, peak = compile_phases(folder, code, runtime)
            s = paths[0]
            t = paths[1] if runtime else ref
            if phase_paths is not None:
                phase_paths[key] = (s, t)
            same_traffic(ref, s, True, split, runtime)
            same_traffic(ref, t, False, False, runtime)
            if not runtime:
                assert (s[0] == ref[0]) == (mode == "output")
            print(key, "S and T sites, virtual peak by phase",
                  [p.total() for p in s], [p.total() for p in t], peak)
            counts = Counter()
            for phase in range(3):
                for group, n in ((s, 5), (t, 6)):
                    counts.update({op: n*v for op, v in group[phase].items()})
            totals[key] = counts
    for key, ops in totals.items():
        diff = ops.copy()
        diff.subtract(totals["control"])
        reads = global_bytes(ops, "ld")
        root_mib = (reads-3*11*16*4)*(N//16)/(1 << 20)
        print(key, "sites/16 coefficients, sites/coordinate, root read MiB, global store MiB",
              ops.total(), ops.total()/16, root_mib, global_bytes(ops, "st")*(N//16)/(1 << 20))
        if key != "control":
            print(key, "opcode changes", {k: v for k, v in sorted(diff.items()) if v})
    return totals


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the layout checks")
    with TemporaryDirectory() as work:
        compare(Path(work), Exchange(first().radix, N))
