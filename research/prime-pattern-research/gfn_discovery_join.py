"""Fuse an octet's Montgomery reduction with the last inverse root or unit fold."""

from argparse import ArgumentParser
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_discovery_centered_pair import variant as skipped
from gfn_discovery_parity_chain import replay
from gfn_discovery_parity_extremes import role, setup, signatures
from gfn_discovery_parity_grid import PRIMES
from gfn_discovery_parity_kernel import rounded, sources
from gfn_discovery_signed_cross import physical
from gfn_dither_columns_ptx import kernel_bodies
from gfn_five_sources import _replace
from gfn_pair_connected import COMPILER


MODES = ("skipped", "unit", "root", "both", "quarter")
DEVICE_MODES = ("unit-wide", "root-wide", "both-wide", "quarter-wide")
UNIT = r"""
// For S = H*R + L, e = (q-1)^2/R represents 1/R in the field.
// Approximate the quotient of H + e*L by q with the fixed slope 4.
PAIR_INLINE S joined_unit(oriented::I dot, U e, S q) {
    const S high = S(dot >> 32);
    const U low = U(dot);
    const W estimate = W(low)*(U(q)-2u) + W(oriented::I(high)*4);
    return S(U(high) + low*e - U(q)*U(estimate >> 32));
}
"""

WEIGHTED = r"""
// R*e = q*v + root.value. Intermediates wrap at 64 and 32 bits.
// Only the low word of the quotient can affect the signed result.
PAIR_INLINE S joined_root(oriented::I dot, Root root, U v, U e, S bias, S q) {
    const S high = S(dot >> 32);
    const U low = U(dot);
    const W bottom = W(low)*v + W(oriented::I(bias));
    const W estimate = bottom + W(oriented::I(high)*root.quotient);
    const U value = U(high)*U(root.value) + low*e;
    return S(value - U(q)*U(estimate >> 32));
}
"""


def wide_products(functions):
    """Keep the low limb unsigned and the high limb signed in device code."""
    if "joined_unit" in functions:
        unit = "    const W estimate = W(low)*(U(q)-2u) + W(oriented::I(high)*4);"
        functions = _replace(functions, unit, """#if defined(__CUDA_ARCH__)
    W bottom, estimate;
    asm("mul.wide.u32 %0, %1, %2;" : "=l"(bottom) : "r"(low), "r"(U(q)-2u));
    asm("mad.wide.s32 %0, %1, 4, %2;" : "=l"(estimate) : "r"(high), "l"(bottom));
#else
"""+unit+"""
#endif""")
    if "joined_root" in functions:
        weighted = """    const W bottom = W(low)*v + W(oriented::I(bias));
    const W estimate = bottom + W(oriented::I(high)*root.quotient);"""
        functions = _replace(functions, weighted, """#if defined(__CUDA_ARCH__)
    W bottom, estimate;
    asm("mad.wide.u32 %0, %1, %2, %3;" : "=l"(bottom)
        : "r"(low), "r"(v), "l"(W(oriented::I(bias))));
    asm("mad.wide.s32 %0, %1, %2, %3;" : "=l"(estimate)
        : "r"(high), "r"(root.quotient), "l"(bottom));
#else
"""+weighted+"""
#endif""")
    return functions


def variant(base, mode):
    if mode not in MODES+DEVICE_MODES:
        raise ValueError("Unknown joined reduction")
    wide = mode in DEVICE_MODES
    mode = mode.removesuffix("-wide")
    data = skipped(base, "skipped")
    header = data[rounded.LAYOUT]
    functions, constants = "", ""
    if mode in ("unit", "both", "quarter"):
        functions += UNIT
        constants += "    const U unit_e = U((W(q-1)*U(q-1)) >> 32);\n"
        header = _replace(header, "fold(oriented::finish(sum,q),-q)", "joined_unit(sum,unit_e,q)")
    if mode in ("root", "both", "quarter"):
        functions += WEIGHTED
        constants += """    const U v = U(inverse.value)*(U(q)-2u);
    const U e = U((W(v)*U(q)+(W(1)<<31)) >> 32);
"""
        if mode == "quarter":
            constants += "    const S bias = inverse.value < 0 ? -(1<<30) : 1<<30;\n"
        else:
            constants += "    const S bias = inverse.quotient >> 1;\n"
        header = _replace(header, "floor_times(oriented::finish(difference,q),inverse,q)",
                          "joined_root(difference,inverse,v,e,bias,q)")
    marker = "PAIR_INLINE void terminal(S* x, S q, const Bank* table, int start)"
    if wide:
        functions = wide_products(functions)
    header = _replace(header, marker, functions+marker)
    data[rounded.LAYOUT] = _replace(header, "    I positive[8], other[8];",
                                    constants+"    I positive[8], other[8];")
    return data


def local(folder, base):
    for mode in ("skipped", "both", "quarter"):
        header = variant(base, mode)[rounded.LAYOUT]
        (folder/(mode+".cuh")).write_text(header.replace("namespace pair_transform", "namespace "+mode))
    for name in (rounded.ARITHMETIC, "gfn_dither_ntt.h"):
        (folder/name).write_text(base[name])
    # Reuse the independent direct sixteen-term and selector oracle.
    original = Path(__file__).with_name("gfn_discovery_terminal_bridge.cpp").read_text()
    common = original[original.index("namespace {"):original.index("void check_row(")]
    (folder/"oracle.hpp").write_text(common+"} // namespace\n")
    binary = folder/"join"
    run([*COMPILER, "-I", folder, Path(__file__).with_suffix(".cpp"), "-o", binary],
        check=True, timeout=60)
    run([binary], input=" ".join(map(str, PRIMES)), text=True, check=True, timeout=90)


def ptx(folder, base):
    control = None
    middles = {}
    for mode in MODES+DEVICE_MODES:
        setup(folder, variant(base, mode))
        kernels = {}
        for name, body, ops in kernel_bodies(folder, "#include <square.cu>\n"):
            assert not any(op.startswith(("call", "ld.local", "st.local")) for op in ops)
            kernels[role(name)] = signatures(body, ops)
            if role(name) == "middle":
                middle = ops
        assert len(kernels) == 7
        flow, memory, _ = kernels.pop("middle")
        assert not any(op.startswith("bra") for op in middle)
        if control is None:
            control = kernels, flow, memory
        assert control == (kernels, flow, memory)
        middles[mode] = middle
        if mode in DEVICE_MODES:
            plain = middles[mode.removesuffix("-wide")]
            pairs = 1 if mode in ("unit-wide", "root-wide") else 2
            assert middle["mad.wide.s32"] == plain["mad.wide.s32"]+8*pairs
        products = {k: count for k, count in middle.items() if k.startswith(("mul.", "mad."))}
        print(mode, "middle PTX, barriers, global loads and products", middle.total(), middle["bar.sync"],
              sum(n for k, n in middle.items() if k.startswith("ld.global")), products)
    return middles


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("task", choices=("local", "physical", "chain", "ptx"))
    parser.add_argument("--mode", choices=MODES, default="both")
    args = parser.parse_args()
    with TemporaryDirectory() as temp:
        folder = Path(temp)
        if args.task == "physical":
            physical(folder, "skipped", args.mode, middle_variant=variant)
        elif args.task == "chain":
            replay(folder, variant(sources(), args.mode))
        elif args.task == "local":
            local(folder, sources())
        else:
            from gfn_discovery_ordinary import plan as second
            first = ptx(folder, sources())
            assert first == ptx(folder, sources(second()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all comparison checks")
    main()
