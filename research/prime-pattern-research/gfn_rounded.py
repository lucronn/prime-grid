"""Generate the rounded signed square from the checked, oriented block schedule."""

from argparse import ArgumentParser
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_five_sources import _replace
import gfn_pair_connected as paired


ROOT = Path(__file__).resolve().parent
ARITHMETIC = "gfn_oriented.cuh"
LAYOUT = "gfn_pair_transform.cuh"


def arithmetic():
    source = (ROOT/ARITHMETIC).read_text()
    start = source.index("struct alignas(8) Root")
    end = source.index("ORIENTED_INLINE S high(")
    source = source[:start]+"""struct alignas(8) Root {
    S value, quotient;
};

inline Root encode(U w, U q) {
    const S t = w>q/2 ? S(w)-S(q) : S(w);
    const S magnitude = S(((W(t<0 ? -t : t)<<32)+q/2)/q);
    return {t,t<0 ? -magnitude : magnitude};
}

// Round to nearest, breaking exact half ties upward.
ORIENTED_INLINE S rounded_high(S x, S y) {
    return S((I(x)*y+(I(1)<<31))>>32);
}

"""+source[end:]
    start = source.index("    const S correction",source.index("ORIENTED_INLINE S times"))
    end = source.index("\n}",start)
    source = source[:start]+"""    const S quotient = rounded_high(x,root.quotient);
    return S(U(x)*U(root.value)-U(quotient)*U(q));"""+source[end:]
    # An even sum can cross signed INT_MAX. Its two possible signs are
    # separated by 2q in the unsigned representation. Differences fit.
    source = _replace(source, "template<bool Swap>", "template<bool Swap, bool EvenPair=false>")
    source = _replace(source, "    const S sum = reduce(a+b,q);", """    const U raw = U(a)+U(b);
    const U threshold = EvenPair ? 2u*U(q) : 0x7fffffffu;
    const S sum = S(raw+(raw>threshold ? U(q) : -U(q)));""")
    return _replace(source, """    a = Negative ? even : center(even,q);
    b = Negative ? odd : center(odd,q);""", """    a = even;
    b = (Reverse || Negative) ? odd : center(odd,q);""")


def layout():
    source = (ROOT/LAYOUT).read_text()
    # Store both words in the broadcast levels and a single signed quotient
    # in the lane-specific levels. Each address uses a compile-time region.
    source = _replace(source, "constexpr int pitch = length+3*(2+32+512+8192+131072)+padding;",
                      """constexpr int deep = 131072;
constexpr int short_inverse = 3*(2+32+512+8192)+padding;
constexpr int pitch = length+short_inverse+3*deep;
struct Bank {
    Root first[deep];
    Root inverse[short_inverse];
    S tail[7*deep];
    S back[3*deep];
};
static_assert(sizeof(Bank)==6501248);""")
    source = _replace(source,"inline void make_roots(Root* out, U q) {",
                      """inline void make_roots(Bank* bank, U q) {
    std::vector<Root> out(pitch);""")
    source = _replace(source, "\n}\n\n// For a run beginning", """
    for (int i=0; i<deep; ++i) bank->first[i] = out[i];
    for (int i=0; i<short_inverse; ++i) bank->inverse[i] = out[length+i];
    for (int i=0; i<10*deep; ++i) {
        const Root r = i<7*deep ? out[deep+i] : out[deep+i+short_inverse];
        if (oriented::rounded_high(r.quotient,S(q))!=r.value)
            throw std::runtime_error("compressed root did not round trip");
        if (i<7*deep) bank->tail[i] = r.quotient;
        else bank->back[i-7*deep] = r.quotient;
    }
}

template<int Base, bool Back=false>
PAIR_INLINE Root load(const Bank* table, int index, S q) {
    if constexpr (Base==deep) {
        const S t = Back ? table->back[index-deep] : table->tail[index-deep];
        return {oriented::rounded_high(t,q),t};
    } else if constexpr (Back) {
        return table->inverse[inverse_start(Base)-length+index-Base];
    } else {
        return table->first[index];
    }
}

// For a run beginning""")
    source = source.replace("const Root* table", "const Bank* table")
    source = source.replace("const Root* roots", "const Bank* roots")
    source = source.replace("roots+field*pitch", "roots+field")
    source = source.replace("table[0].value", "table->first[0].value")
    source = source.replace("    const Root* normal = table+start;\n", "")
    for base in ("Base", "131072"):
        source = _replace(source, f"    const Root* mirrored = table+(3*{base}-1-start);\n", "")
    start = source.index("            constexpr int extra")
    end = source.index("            #pragma unroll",start)
    source = source[:start]+"""            const int index = (!direct && (Inverse ? !swap : reverse))
                ? 3*Base-1-start+mirror : start+slot;
            const Root w = direct && Inverse ? load<Base,true>(table,index,q)
                                             : load<Base>(table,index,q);
"""+source[end:]
    source = _replace(source,"normal[(3+group)*131072]", "load<deep>(table,start+(3+group)*deep,q)")
    source = _replace(source,"mirrored[(6-group)*131072]", "load<deep>(table,(9-group)*deep-1-start,q)")
    for swap in ("true","false"):
        source = _replace(source, f"inverse<{swap}>(v[0]", f"inverse<{swap},true>(v[0]")
    source = _replace(source,"std::vector<Root> roots()", "std::vector<Bank> roots()")
    source = _replace(source,"std::vector<Root> table(fields*pitch);", "std::vector<Bank> table(fields);")
    return _replace(source,"table.data()+j*pitch","table.data()+j")


def host_source():
    source = paired.TRANSFORM.read_text()
    source = source.replace("const Root* w", "const Bank* w")
    source = source.replace("w[0].value", "w->first[0].value")
    source = _replace(source, "std::vector<Root> w(pitch);", "std::vector<Bank> w(1);")
    source = _replace(source, "table.data()+field*pitch", "table.data()+field")
    start = source.index("            std::vector<Root> damaged")
    end = source.index("            replay(input.data()",start)
    source = source[:start]+"""            std::vector<Bank> damaged(w,w+1);
            damaged[0].back[7] = damaged[0].back[6];
            assert(w->back[7]!=w->back[6]);
"""+source[end:]
    return _replace(source, "table.size()*sizeof(Root)", "table.size()*sizeof(Bank)")


def grid_export(source, d, shift):
    """Bind an export kernel to the exact physical base, including its low bits."""
    assert paired.boundary.SMALL <= (d << shift)**4 <= paired.boundary.LARGE
    export = _replace(source,
                      "constexpr Z C = Z(PACKED_D)*PACKED_D*(1<<16);",
                      """constexpr Z base = Z(PACKED_D)<<GFN_BASE_SHIFT;
constexpr Z C = base*base;""")
    return _replace(export, "static_assert(3256033567u <= PACKED_D && PACKED_D <= 3536515888u);",
                      f"static_assert(base == {d << shift}ULL && GFN_BASE_SHIFT == {shift});")


def stage_grid(folder, d, shift):
    """Specialize the signed boundary for an even base on a search grid."""
    boundary, carry = paired.boundary, paired.carry
    boundary.bounds()
    (folder/"gfn_dither_export.cuh").write_text(grid_export(boundary.export_source(), d, shift))
    (folder/"gfn_dither_refresh.cuh").write_text(boundary.refresh_source())
    (folder/"gfn_refresh_plan.h").write_text(boundary.refresh_plan(d, shift=shift))
    (folder/"gfn_export_plan.h").write_text(boundary.export_plan(d, shift=shift))
    (folder/carry.KERNEL).write_text(carry.signed_source((ROOT/carry.KERNEL).read_text(), False))
    (folder/carry.PLAN).write_text("".join(carry.specialization(d, m, shift=shift) for m in (1, 3)))


def check(folder, only):
    (folder/ARITHMETIC).write_text(arithmetic())
    (folder/LAYOUT).write_text(layout())
    host = folder/paired.TRANSFORM.name
    host.write_text(host_source())
    compiler = [*paired.COMPILER, "-I", folder, "-I", ROOT]
    if only in (None,"transform"):
        run([*compiler, host, "-o", folder/"square"], check=True, timeout=40)
        run([folder/"square"], check=True, timeout=60)
    if only in (None,"connected","grid","grouped"):
        obj = folder/"layout.o"
        run([*compiler, "-DDITHER_COMBINED", "-c", host, "-o", obj], check=True, timeout=40)
        connected = folder/paired.CONNECTED.name
        connected.write_text(paired.CONNECTED.read_text())
        cases = [(8, d) for d in paired.AXES] if only in (None, "connected") else []
        if only in (None, "grid", "grouped"):
            from gfn_disjoint_grid import RANKS
            from gfn_shift_four import ENDS
            cases.extend(((1, RANKS[0]), (4, ENDS[6])))
        for shift, d in cases:
            if shift == 8:
                paired.stage(folder, d)
            else:
                stage_grid(folder, d, shift)
            flags = [f"-DPACKED_D={d}ULL", f"-DGFN_BASE_SHIFT={shift}"]
            if only == "grouped":
                group = 128 if shift == 1 else 256
                flags.append(f"-DGFN_DRAW_GROUP={group}")
                print("Grouped draws", group, "at shift", shift)
            run([*compiler, *flags, "-isystem", "/opt/homebrew/include",
                 "-L/opt/homebrew/lib", connected, obj, "-lgmpxx", "-lgmp", "-o", folder/"connected"],
                check=True, timeout=40)
            run([folder/"connected"], check=True, timeout=60)
            if shift != 8 and only != "grouped":
                (folder/"cuda_runtime.h").write_text(paired.RUNTIME+paired.EXTRA)
                counts = paired.totals(paired.kernels(folder, paired.ARITHMETIC, *flags))
                print("Search base, shift, transform and boundary counts", d << shift, shift, *counts)
    if only in (None,"compiler"):
        paired.compare(folder)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Arithmetic checks require assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--only",choices=("transform","connected","grid","grouped","compiler"))
    with TemporaryDirectory() as tmp:
        check(Path(tmp), parser.parse_args().only)
