"""Generate the physical eleven-plane square and its parity-aware carry paths."""

from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

import gfn_aligned_octet_tiles as tiles
import gfn_discovery_direct_exit as exit_study
import gfn_discovery_direct_kernel as kernel
from gfn_discovery_parity_check import BLOCK, N, Plan, R, center, nearest
from gfn_discovery_parity_grid import PRIMES, VARIABLE
from gfn_discovery_parity_transform import parity_layout
from gfn_dither_columns_ptx import kernel_bodies
from gfn_dither_device import initializer, row
from gfn_five_sources import _replace
from gfn_ring_t4 import columns
from gfn_skip_layers import arithmetic, rounded
from structure import progression_primes


EXIT = "gfn_discovery_direct_exit.cuh"
ROOT = kernel.ROOT
ADDITIONAL = ", const uint8_t* parity, uint8_t* next"


def plan():
    variable = [VARIABLE[i] for i in (0, 1, 10, 16, 21)]
    p = Plan(variable, list(PRIMES[:6]), 484, Counter())
    assert p.radix == 535255573885629324128182618837934620010063331812
    assert all(pow(p.radix, N, q) != q-1 for q in progression_primes(2*N, (1 << 32)-1))
    return p


def parameters(p, a):
    weights = [nearest(a*x*BLOCK**2, p.radix) for x in p.cofactors]
    hi = [nearest(w, BLOCK) for w in weights]
    lo = [w-h*BLOCK for w, h in zip(weights, hi, strict=True)]
    reciprocal = nearest(BLOCK**2*p.radix, a*p.t)
    whole = nearest(a*p.t, p.radix)
    frac = nearest((a*p.t-whole*p.radix)*BLOCK, p.radix)
    outputs = []
    for i, (q, _, _, scale) in enumerate(p.fields):
        if i < 5:
            factors = [a*x for x in p.cofactors]+[a*p.t, 1]
        else:
            factors = [-p.radix, 1, a*p.cofactors[i-5]]
        outputs.append(row([center(f*R*scale, q) for f in factors], 8 if i < 5 else 2))
    values = [initializer(q for q, *_ in p.fields), "{}", "{}", "true", "{}",
              initializer(center(p.radix, q) for q in p.fixed),
              initializer(row(matrix_row, 4) for matrix_row in p.matrix),
              row(hi, 6), row(lo, 6), reciprocal, whole, frac, initializer(outputs)]
    return f"""template<>
DIRECT_STEP constexpr Plan parameters<{a}>() {{
    return {initializer(values)};
}}
"""


def carry():
    source = (ROOT/kernel.CARRY).read_text()
    source = _replace(source, "First recover(const U* input, int stride)",
                      "First recover(const U* input, int stride, const uint8_t* parity, U index)")
    source = _replace(source, "    return result;\n}\n\ntemplate<int A>\nDIRECT_STEP Projection", """
    // Off-diagonal terms cancel modulo two, including the negated wrap.
    const U diagonal = (index&1) ? 0u : U(parity[index/2]^parity[index/2+(1u<<20)]);
    const U beta = diagonal^U(x[0]^x[1]^x[2]^x[3]^x[4]);
    const S w = result.sent[0];
    const U sign = U(w>>31);
    const U mismatch = 0u-((beta^U(w))&1u);
    result.sent[0] = S(U(w)-(((U(plan.q[5])^sign)-sign)&mismatch));
    return result;
}

template<int A>
DIRECT_STEP Projection""")
    source = _replace(source, "const S level = -S(I(W(scaled)+(W(1)<<47))>>48);", """
    const S z = S(scaled>>48);
    const S flip = (z^previous[0]^v[0]^v[1]^v[2]^v[3]^v[4]^v[5])&1;
    const S level = -z-flip;""")
    source = _replace(source, "v[7] = 0;", "v[7] = previous[0]&1;")
    source = _replace(source, "DIRECT_STEP void emit(", "DIRECT_STEP uint8_t emit(")
    source = _replace(source, "    x.terms[7] = previous;", """
    const uint8_t bit = uint8_t((x.terms[7]^previous)&1);
    x.terms[7] = previous;""")
    return _replace(source, "\n}\n} // namespace direct", "\n    return bit;\n}\n} // namespace direct")


def ring():
    source = (ROOT/kernel.RING).read_text()
    source = _replace(source, "int first, S& edge)", "int first, S& edge, const uint8_t* parity)")
    source = _replace(source, "int first, int t, S& edge)", "int first, int t, S& edge"+ADDITIONAL+")")
    source = _replace(source, "fields*plane+local,plane);", "fields*plane+local,plane,parity,index);")
    source = _replace(source, "recover<A>(current,plane);", "recover<A>(current,plane,parity,index);")
    return _replace(source, "direct::emit<A>(y,h,current,plane);",
                    "next[index] = direct::emit<A>(y,h,current,plane);")


def dispatch():
    source = kernel.header(True)
    source = _replace(source, "const uint16_t* draws) {", "const uint16_t* draws"+ADDITIONAL+") {")
    source = _replace(source, "first,edge_slope);", "first,edge_slope,parity);")
    return _replace(source, "first,t,edge_slope);", "first,t,edge_slope,parity,next);")


def standalone():
    source = (ROOT/EXIT).read_text()
    source = _replace(source, "First load(const U* input,", "First load(const U* input, const uint8_t* parity,")
    source = _replace(source, "input+source(i),plane);", "input+source(i),plane,parity,i);")
    source = _replace(source, "void finish(Projection& y, U* output,",
                      "void finish(Projection& y, U* output, uint8_t* next,")
    source = _replace(source, "        direct::emit<A>", "        next[i] = direct::emit<A>")
    source = _replace(source, "U* __restrict__ output) {", "U* __restrict__ output"+ADDITIONAL+") {")
    source = _replace(source, "load<A>(input,i,state,lane)", "load<A>(input,parity,i,state,lane)")
    return _replace(source, "finish<A>(y,output,i,state,lane)", "finish<A>(y,output,next,i,state,lane)")


def sources(p=None):
    p = plan() if p is None else p
    layout = kernel.dispatch.wide.wide_layout(columns(parity_layout()), True)
    layout = tiles.grouped(tiles.tile_transform(layout), tiles.SIGNED)
    unit = kernel.UNIT.replace("unsigned*,unsigned*,", "unsigned*,")+exit_study.UNIT
    assert unit.count(");") == 4
    unit = unit.replace(");", ", const uint8_t*, uint8_t*);")
    return {
        kernel.PLAN: "".join(parameters(p, a) for a in (1, 3)),
        kernel.CARRY: carry(), kernel.RING: ring(), EXIT: standalone(),
        kernel.dispatch.HEADER: dispatch(), kernel.dispatch.TABLE: kernel.table(),
        kernel.KERNEL: f"#include <{kernel.RING}>\n#include <{kernel.dispatch.HEADER}>\n",
        rounded.LAYOUT: layout,
        rounded.ARITHMETIC: arithmetic([q for q, *_ in p.fields]),
        "gfn_dither_ntt.h": (ROOT/"gfn_dither_ntt.h").read_text(),
        "square.cu": unit,
    }


def compile_paths(folder, data, parity):
    for name, source in data.items():
        (folder/name).write_text(source)
    (folder/"cuda_runtime.h").write_text(kernel.RUNTIME+kernel.WARP+kernel.EXTRA+kernel.SHUFFLE)
    (folder/"cooperative_groups.h").write_text(kernel.STUB)
    totals = {}
    for name, body, ops in kernel_bodies(folder, "#include <square.cu>\n"):
        if "pipeline" in name:
            role = "pipeline"+name.split("ILi")[1][0]
            assert body.count("barrier.sync 1, 512;") == 2
            assert body.count("barrier.sync 2, 512;") == 1
            assert ops["bar.warp.sync"] == 1 and ops["ld.const.b32"] == 1
        elif "direct_exit" in name:
            role = "exit"+name.split("ILi")[1][0]
            assert ops["bar.sync"] == 2
        elif "columns" in name:
            role = "inverse" if "ILb1E" in name else "forward"
        else:
            assert "middle" in name
            role = "middle"
        if role.startswith(("exit", "pipeline")):
            assert ops["st.global.b8"] == int(parity)
            assert ops["ld.global.b8"] == (4 if role.startswith("pipeline") else 2)*int(parity)
        assert role not in totals
        totals[role] = sum(ops.values())
    assert len(totals) == 7
    print("Parity enabled, Clang virtual sites", parity, totals)
    return totals


if __name__ == "__main__":
    from gfn_discovery_shift_slice import sources as control

    if not __debug__:
        raise RuntimeError("enable compiler checks")
    with TemporaryDirectory() as tmp:
        baseline = compile_paths(Path(tmp), control("high"), False)
        trial = compile_paths(Path(tmp), sources(), True)
    print("Site changes", {key: trial[key]-baseline[key] for key in baseline})
