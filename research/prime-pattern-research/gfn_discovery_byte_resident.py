"""Insert the shared byte products only at internal resident square boundaries."""

from pathlib import Path

from gfn_discovery_byte_fan import coefficients, offset, root
from gfn_discovery_parity_kernel import plan
from gfn_family_column_middle import UNIT, sources as baseline
from gfn_five_sources import _replace


HERE = Path(__file__).resolve().parent
FAN = "gfn_discovery_byte_fan.cuh"
HEADER = "gfn_discovery_byte_resident.cuh"
PANELS = "gfn_discovery_byte_panels.inc"
LAYOUT = "gfn_skipped_pair_transform.cuh"
DISPATCH = "gfn_skipped_dispatch.cuh"
RING = "gfn_skipped_direct_ring.cuh"
PLAN = "gfn_discovery_direct_plan.h"
REFERENCE = (HERE/"gfn_discovery_byte_fan.cpp").read_text()


def shifted_plan():
    """Keep both output constants identical to the host-checked specialization."""
    block = REFERENCE.split("namespace direct {\n")[1].split("} // namespace direct")[0]
    assert block.count("constexpr Plan ") == 3
    return block.replace("constexpr Plan ", "DIRECT_STEP constexpr Plan ")


def matrix(q, inverse):
    """The column operand has four consecutive bytes for each of 32 lanes."""
    rows = []
    for table in coefficients(q, inverse):
        lanes = []
        for column in table:
            assert len(column) == 16
            for j in range(0, 16, 4):
                word = bytes(x & 255 for x in column[j:j+4])
                lanes.append(f"0x{int.from_bytes(word, 'little'):08x}u")
        assert len(lanes) == 32
        rows.append("{" + ", ".join(lanes) + "}")
    assert len(rows) == 6
    unit = pow(root(q, 16), 4, q)
    return f"{{{q}u, {unit}u, {offset(q)}u, {{\n" + ",\n".join(rows) + "\n}}"


def panels():
    """Generate only the eleven d=484 fields, in their physical plane order."""
    fields = [q for q, *_ in plan().fields]
    images = ["{" + matrix(q, False) + ",\n" + matrix(q, True) + "}" for q in fields]
    table = "static constexpr Matrix matrices[folded_transform::fields][2] = {\n"
    table += ",\n".join(images) + "\n};\n"
    for i in range(len(fields)):
        table += (f"static_assert(matrices[{i}][0].q==folded_transform::primes[{i}] && "
                  f"matrices[{i}][1].q==folded_transform::primes[{i}]);\n")

    # Reuse the same twiddle signs and lane indices as the full square check.
    start = REFERENCE.index("template<bool Inverse>\nvoid roots_for(")
    end = REFERENCE.index("// Compare both layers", start)
    return table + _replace(REFERENCE[start:end], "void roots_for(", "void complete_panel(")


STORAGE = """struct Staged {
    fan::Quad column[2048];
    CarryStorage carry;
    fan::Slot banks[2];
};
static_assert(offsetof(Staged,carry)==32768 && offsetof(Staged,banks)==45504);
static_assert(sizeof(Staged)==58240 && sizeof(Staged)<=shared_bytes);

"""

PRELOAD = """    const U tag = dispatch_words[1][id][epochs];
    const int slot = lane>>9;
    const int vector = lane&511;
    const U field = (tag>>(4*slot))&15u;
    if (field!=15 && vector<fan::slot_vectors)
        fan::copy_vector(staged[0].banks[slot],roots[field],vector);
"""

COLUMN = """template<bool Inverse>
OCTET_INLINE void column(Column job, fan::Quad* shared, int lane) {
    const auto* bank = &job.bank->roots;
    const auto* panel = &job.bank->panel[Inverse];
    const S q = bank->first[0].value;
    if constexpr (Inverse) fan::inner<true>(job.address,shared,bank,lane,q);
    else fan::outer<false>(job.address,shared,panel,lane,q);
    asm volatile("barrier.sync 1, 512;" ::: "memory");
    if constexpr (Inverse) fan::outer<true>(job.address,shared,panel,lane,q);
    else fan::inner<false>(job.address,shared,bank,lane,q);
}

"""


def dispatch(text):
    """Keep the separately callable, unstaged control on its original signed path."""
    original, resident = text.split("namespace resident {")
    start = resident.index("using folded_transform::Compact;")
    end = resident.index("struct Column {", start)
    resident = resident[:start] + STORAGE + resident[end:]
    assert resident.count("const Compact*") == 2
    resident = resident.replace("const Compact*", "const fan::Slot*")
    start = resident.index("template<bool Inverse>\nOCTET_INLINE void column(")
    end = resident.index("template<int A>", start)
    resident = resident[:start] + COLUMN + resident[end:]
    start = resident.index("    if (lane<640)")
    end = resident.index("    __syncthreads();", start)
    resident = resident[:start] + PRELOAD + resident[end:]
    resident = _replace(resident, "advance<A>(work,", "advance<A,true>(work,")
    return original + f'#include "{HEADER}"\nnamespace resident {{' + resident


def four_products(text):
    """Pack each half separately, then add and subtract the packed integers."""
    begin = text.index("            const Duo lo = product<0>")
    end = text.index("            result.x[0]", begin)
    assert text[begin:end].count("product<") == 6
    return text[:begin] + """            const S common_l = pack(product<0>(group,v,bit,t,weights,{0,0}));
            const S common_h = pack(product<1>(group,v,bit,t,weights,{0,0}));
            const S private_l = pack(product<2>(group,v,bit,t,weights,{0,0}));
            const S private_h = pack(product<3>(group,v,bit,t,weights,{0,0}));
            const S a = common_l+private_l, b = common_h+private_h;
            const S c = common_l-private_l, d = common_h-private_h;
""" + text[end:]


def sources(*, four=False):
    data = baseline()
    data[FAN] = (HERE/FAN).read_text()
    if four:
        data[FAN] = four_products(data[FAN])
    data[HEADER] = (HERE/HEADER).read_text()
    data[PANELS] = panels()
    # Panel roots are prepared on the host using the scalar gather itself.
    gather = "PAIR_INLINE LayerRoots<(1<<Depth)> layer_roots("
    data[LAYOUT] = _replace(data[LAYOUT], gather,
                            "#if defined(__CUDACC__) || defined(__CUDA__)\n"
                            "__host__\n#endif\n" + gather)
    data[PLAN] += "\n" + shifted_plan()
    data[RING] = _replace(data[RING], "template<int A>\nRING_STEP void advance(",
                          "template<int A, bool Fan=false>\nRING_STEP void advance(")
    data[RING] = _replace(data[RING], "direct::emit<A>(y,h,current,plane)",
                          "direct::emit<Fan ? A+10 : A>(y,h,current,plane)")
    data[DISPATCH] = dispatch(data[DISPATCH])
    assert data[UNIT].count("folded_transform::roots,") == 3
    trial = data[UNIT].replace("folded_transform::roots,", "fan::roots,")
    trial = _replace(trial, "PASS STAGED MIDDLE", "PASS STAGED FAN")
    data[UNIT] = _replace(trial, '#include "gfn_both_segment.cuh"',
                          f'#include "gfn_both_segment.cuh"\n#include "{HEADER}"')
    return data
