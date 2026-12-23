"""Build and check the signed T4 carry with seeded, constant-coefficient dense dots."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_five_sources import _replace


HEADER = "gfn_pair_carry.cuh"
PLAN = "gfn_pair_plan.h"


# Each coefficient is a template argument, so NVCC need not infer an
# immediate from an unrolled loop. A comma fold orders the partial sums.
PRODUCTS = r"""
template<S Coefficient>
DITHER_STEP I accumulate(S x, I seed) {
#if defined(__CUDA_ARCH__)
    I result;
    asm("mad.wide.s32 %0, %1, %2, %3;" : "=l"(result)
        : "r"(x), "n"(Coefficient), "l"(seed));
    return result;
#else
    return I(x)*Coefficient+seed;
#endif
}

template<S... Coefficients>
DITHER_STEP I dense_dot(const S* x, I seed=0) {
    int k = 0;
    ((seed = accumulate<Coefficients>(x[k++],seed)), ...);
    return seed;
}
"""


def dense_dot(row, count=12, seed="0"):
    columns = [f"{row}.a[{k}]" for k in range(count)]
    groups = [",".join(columns[k:k+4]) for k in range(0, count, 4)]
    return "dense_dot<\n        "+",\n        ".join(groups)+f">(x.t,{seed})"


def carry_source(source):
    """Keep the paired control available and specialize launch<false> for this grid."""
    if 'namespace pair_carry {' not in source or '#include "gfn_pair_plan.h"' not in source:
        raise ValueError("expected the signed pair carry and plan")
    helpers = """
template<int Multiplier, int j>
DITHER_STEP S dense_quotient(const Lift& x, I small) {
    constexpr Plan p = parameters<Multiplier>();
    constexpr Row row = p.matrix[j];
    const I value = """+dense_dot("row", seed="small")+""";
    return montgomery(value,p.q[j],p.recenter[j]);
}

template<int Multiplier, int j>
DITHER_STEP S dense_emit(const Lift& x, const Quotient& current, const Quotient& prev, U i) {
    constexpr Plan p = parameters<Multiplier>();
    const I seed = i ? prev.z[j] : -prev.z[j];
    const I partial = accumulate<p.cancel[j]>(current.z[j],seed);
    return montgomery(accumulate<p.raw[j]>(x.t[j],partial),p.q[j],false);
}
"""
    # The two slope dots occur before montgomery, so place the product
    # primitives ahead of lift and the field-specific helpers after it.
    lift = "template<bool Paired, int Multiplier>\nDITHER_STEP Slope lift"
    source = _replace(source, lift, PRODUCTS+"\n"+lift)
    quotient = "template<bool Paired, int Multiplier>\nDITHER_STEP Quotient quotient"
    source = _replace(source, quotient, helpers+"\n"+quotient)
    for name in ("slope_hi", "slope_lo", "frac_hi", "frac_lo"):
        row = "p."+name
        count = 10 if name == "slope_hi" else 12
        original = f"dot<Paired{',10' if count == 10 else ''}>(x.t,{row},x.common)"
        source = _replace(source, original, f"(Paired ? {original} : {dense_dot(row, count)})")
    # Both static field indices and static column indices are required for
    # the immediate constraint. The original paths remain the host control.
    matrix = """    #pragma unroll
    for (int j=0; j<fields; ++j) {
        const I value = dot<Paired>(x.t,p.matrix[j],x.common)+small;
        result.z[j] = montgomery(value,p.q[j],p.recenter[j]);
    }"""
    emit = """    #pragma unroll
    for (int j=0; j<fields; ++j) {
        const I value = I(x.t[j])*p.raw[j]+I(current.z[j])*p.cancel[j]
                      + (i ? prev.z[j] : -prev.z[j]);
        const S word = montgomery(value,p.q[j],false);
        dst[j*n+i] = U(word);
    }"""
    source = _replace(source, "template<int Multiplier>\nDITHER_STEP void emit",
                      "template<int Multiplier, bool Paired>\nDITHER_STEP void emit")
    source = _replace(source, "emit<Multiplier>(x,z,prev,", "emit<Multiplier,Paired>(x,z,prev,")
    for block, line in (
        (matrix, "result.z[{j}] = dense_quotient<Multiplier,{j}>(x,small);"),
        (emit, "dst[{j}*n+i] = U(dense_emit<Multiplier,{j}>(x,current,prev,i));"),
    ):
        reference = "\n".join("    "+part for part in block.splitlines())
        dense = "\n".join("        "+line.format(j=j) for j in range(11))
        source = _replace(source, block, "    if constexpr (Paired) {\n"+reference+
                          "\n    } else {\n        static_assert(fields==11);\n"+dense+"\n    }")
    return source


# Emulate signed mad.wide.s32 independently using unsigned halves and a
# carry from the low addition. Instrument only the temporary CPU translation.
EMULATE = """
    const I exact = I(x)*Coefficient+seed;
    const W product = W(U(x))*U(Coefficient);
    U hi = U(product>>32);
    if (x < 0) hi -= U(Coefficient);
    if (Coefficient < 0) hi -= U(x);
    const W lo = W(U(product))+U(seed);
    hi += U(W(seed)>>32)+U(lo>>32);
    assert(((W(hi)<<32) | U(lo)) == W(exact));
    ++emulated;
    return exact;"""


def host_check(folder, flags):
    """Replay both implementations with a GMP oracle at the actual shifted base."""
    from gfn_pair_kernel import ROOT, host_check as oracle

    header = (folder/HEADER).read_text()
    instrumented = _replace(header, "template<S Coefficient>", "inline W emulated = 0;\ntemplate<S Coefficient>")
    instrumented = _replace(instrumented, "    return I(x)*Coefficient+seed;", EMULATE)
    (folder/"host.cuh").write_text("#include <cassert>\n"+instrumented)
    source = oracle(False).replace("dither_carry", "pair_carry")
    source = _replace(source, HEADER, "host.cuh")
    source = _replace(source, "emit<A>(", "emit<A,Paired>(")
    source = _replace(source, "const Z base = "+"*".join(["(Z(PACKED_D)<<8)"]*4)+";",
                      "const Z b = Z(PACKED_D)<<GFN_BASE_SHIFT;\nconst Z base = b*b*b*b;")
    # Opposite seeds separated by R must shift a lazy quotient by one.
    # A nonzero previous word must change sign only at the wrap.
    source = _replace(source, "    assert(wrap.z[0] != wrong.z[0]);", """
    assert(wrap.z[0] != wrong.z[0]);
    const I half = I(1)<<31;
    assert((dense_quotient<A,0>(x,half) == dense_quotient<A,0>(x,-half)+1));
    Quotient unit{};
    unit.z[0] = 1;
    assert((dense_emit<A,0>(x,wrap,unit,0) != dense_emit<A,0>(x,wrap,unit,1)));
    assert(emulated > 0);
    std::cout << "Multiplier " << A << ", emulated signed products " << emulated << '\\n';
    emulated = 0;""")
    src = folder/"check.cpp"
    src.write_text(source)
    run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", *flags,
         "-I", folder, "-I", ROOT, "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib",
         src, "-lgmpxx", "-lgmp", "-o", folder/"check"], timeout=30, check=True)
    run([folder/"check"], timeout=15, check=True)


def check(folder):
    from gfn_dither_columns_ptx import CARRY, RUNTIME, kernels
    from gfn_grid_t4 import CASES
    from gfn_pair_envelope import MAX_BASE, MIN_BASE, word_bounds
    from gfn_warp_soak_t4 import configuration

    word_bounds()
    (folder/"cuda_runtime.h").write_text(RUNTIME)
    control = CARRY.replace("dither_carry", "pair_carry")
    trial = _replace(control, "launch<true>", "launch<false>")
    for point, (shift, d, _) in CASES.items():
        assert MIN_BASE <= d << shift <= MAX_BASE
        data = configuration(point).payload()
        flags = [f"-DPACKED_D={d}UL", f"-DGFN_BASE_SHIFT={shift}"]
        (folder/PLAN).write_text(data[PLAN])
        (folder/HEADER).write_text(carry_source(data[HEADER]))
        host_check(folder, flags)
        print("Shift, GMP/UBSan coefficients, parity, scale and wrap controls passed", shift, 8192)
        counts = {}
        for source in (control, trial):
            for name, ops in kernels(folder, source, *flags):
                multiplier = next(m for m in (1, 3) if f"Li{m}E" in name)
                assert ops["bar.sync"] == 2
                assert ops["mad.wide.s32"] == (200 if source == trial else 0)
                counts.setdefault(multiplier, []).append(sum(ops.values()))
        assert sorted(counts) == [1, 3]
        for multiplier, (paired, dense) in counts.items():
            assert dense < paired
            print("Shift, multiplier, paired and dense virtual instructions", shift, multiplier, paired, dense)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic assertions")
    with TemporaryDirectory() as tmp:
        check(Path(tmp))
