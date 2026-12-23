"""Apply wrapping arithmetic to the actual parity columns and signed octets."""

from pathlib import Path
import re
from tempfile import TemporaryDirectory

from gfn_discovery_parity_chain import replay
from gfn_discovery_parity_kernel import rounded, sources
from gfn_five_sources import _replace


CONSTANTS = """
// Preserve the signed root for the last join and use two spare root slots.
constexpr int unit_slot = 2+2*root_rows;
constexpr int entry_slot = unit_slot+1;
static_assert(entry_slot < single_capacity);

// For wrapping weights the two members are high and signed low limbs of
// round(R^2*w/q). The input is the ordinary signed root and round(R*w/q).
inline Root wrapping_root(Root w, U q) {
    using oriented::I;
    const I residual = (I(1)<<32)*w.value-I(q)*w.quotient;
    const W magnitude = W(residual < 0 ? -residual : residual);
    const S low = S(((magnitude<<32)+q/2)/q);
    return {w.quotient,residual < 0 ? -low : low};
}
"""


ARITHMETIC = """
PAIR_INLINE S encode_product(S y, Root w) {
    return S(U(y)*U(w.value)+U(oriented::rounded_high(y,w.quotient)));
}

PAIR_INLINE Root expand_weight(S t, S nq, Root unit) {
    const S residue = S(U(t)*U(nq));
    return {t,encode_product(residue,unit)};
}

PAIR_INLINE U correction(S x, S q, Root unit) {
    return U(oriented::rounded_high(S(U(q)*U(x)),-unit.value));
}

PAIR_INLINE void deep_split(S& a, S& b, Root w, S q) {
    const U x = U(a);
    const U y = U(encode_product(oriented::rounded_high(b,q),w));
    a = S(x+y);
    b = S(x-y);
}

"""


PAIR = """
template<bool Inverse, int Base, int Depth, int Group, bool PlainLeft>
PAIR_INLINE void column_pair(S& a, S& b, S q, const Bank* table, Root w) {
    constexpr bool direct = Base>1 && Depth<2;
    if constexpr (!Inverse) {
        constexpr bool reverse = !direct && (Group&2);
        const S input = reverse ? b : a;
        const S other = reverse ? a : b;
        U x = U(input);
        S y = other;
        if constexpr (Base==1) {
            x = U(encode_product(input,table->first[unit_slot]));
        } else {
            if constexpr (Depth&1) x += correction(input,q,table->first[unit_slot]);
            y = oriented::rounded_high(other,q);
        }
        const U product = U(encode_product(y,w));
        a = S(reverse ? x-product : x+product);
        b = S(reverse ? 0u-x-product : x-product);
    } else if constexpr (Base==1) {
        const S plain = oriented::rounded_high(S(U(a)+U(b)),q);
        const S delta = oriented::rounded_high(S(U(b)-U(a)),q);
        a = plain;
        b = oriented::times(delta,w,q);
    } else {
        constexpr bool swap = Depth>0 && (Group&1);
        U x = U(a), y = U(b);
        if constexpr (!(Depth&1)) {
            if constexpr (PlainLeft) x += correction(a,q,table->first[unit_slot]);
            else y += correction(b,q,table->first[unit_slot]);
        }
        const S delta = S(direct || swap ? x-y : y-x);
        const S product = encode_product(oriented::rounded_high(delta,q),w);
        a = swap ? product : S(x+y);
        b = swap ? S(x+y) : product;
    }
}

"""


EXPLICIT_PRODUCT = """
    const S rounded = oriented::rounded_high(y,w.quotient);
#if defined(__CUDA_ARCH__)
    U result;
    asm("mad.lo.u32 %0, %1, %2, %3;" : "=r"(result) : "r"(y), "r"(w.value), "r"(rounded));
    return S(result);
#else
    return S(U(y)*U(w.value)+U(rounded));
#endif"""


SUMS = """
// Form x+y and x-y before applying the correction on the selected arm.
template<bool PlainLeft>
PAIR_INLINE void corrected_pair(U x, U y, U adjust, U& sum, U& difference) {
    U plus, minus;
#if defined(__CUDA_ARCH__)
    asm("add.u32 %0, %1, %2;" : "=r"(plus) : "r"(x), "r"(y));
    asm("sub.u32 %0, %1, %2;" : "=r"(minus) : "r"(x), "r"(y));
#else
    plus = x+y;
    minus = x-y;
#endif
    sum = plus+adjust;
    difference = PlainLeft ? minus+adjust : minus-adjust;
}
"""


def explicit_sums(source):
    source = _replace(source, ARITHMETIC, ARITHMETIC+SUMS)
    source = _replace(source, "            if constexpr (Depth&1) x += correction(input,q,table->first[unit_slot]);\n", "")
    source = _replace(source, """        a = S(reverse ? x-product : x+product);
        b = S(reverse ? 0u-x-product : x-product);""",
                      """        U sum = x+product, difference = x-product;
        if constexpr (Base>1 && (Depth&1)) {
            const U adjust = correction(input,q,table->first[unit_slot]);
            corrected_pair<true>(x,product,adjust,sum,difference);
        }
        a = S(reverse ? difference : sum);
        b = S(reverse ? 0u-sum : difference);""")
    start = source.index("        U x = U(a), y = U(b);")
    end = source.index("        const S product = encode_product", start)
    source = source[:start]+"""        U sum = U(a)+U(b), difference = U(a)-U(b);
        if constexpr (!(Depth&1)) {
            const U adjust = correction(PlainLeft ? a : b,q,table->first[unit_slot]);
            corrected_pair<PlainLeft>(U(a),U(b),adjust,sum,difference);
        }
        const S delta = S(direct || swap ? difference : 0u-difference);
"""+source[end:]
    return _replace(source, """        a = swap ? product : S(x+y);
        b = swap ? S(x+y) : product;""",
                    """        a = swap ? product : S(sum);
        b = swap ? S(sum) : product;""")


MODES = ("wrapping", "mad", "sums", "subtract", "narrow")


DECODE = """
PAIR_INLINE S decode_word(S x, S q) {
    const S decoded = oriented::rounded_high(x,q);
#if defined(__CUDA_ARCH__)
    S result;
    asm("mov.b32 %0, %1;" : "=r"(result) : "r"(decoded));
    return result;
#else
    return decoded;
#endif
}
"""


def wrapping_layout(source, mode="wrapping"):
    """Keep all physical root planes, exchanges, grouping and dispatch."""
    marker = "inline void make_roots(Bank* bank, U q) {"
    source = _replace(source, marker, CONSTANTS+"\n"+marker)
    source = _replace(source, "    bank->first[1] = out[1];", """    bank->first[1] = out[1];
    bank->first[unit_slot] = wrapping_root(oriented::encode(1,q),q);
    bank->first[entry_slot] = wrapping_root(out[1],q);
    for (int i=2; i<deep; ++i) out[i] = wrapping_root(out[i],q);
    for (int i=length; i<pitch; ++i) out[i] = wrapping_root(out[i],q);""")
    source = _replace(source, "return {{table->first[1]}};",
                      "return {{table->first[Inverse ? 1 : entry_slot]}};")
    start = source.index("PAIR_INLINE S fold(")
    end = source.index("PAIR_INLINE S half_fold(", start)
    source = source[:start]+ARITHMETIC+source[end:]
    for i in range(8):
        source = _replace(source, f"half_fold(v[{i}],nq)", f"oriented::rounded_high(v[{i}],q)")
    source = _replace(source, "    const Root inverse = load<deep,true>(table,start,q);",
                      """    const Root unit = table->first[unit_slot];
    const Root inverse = expand_weight(table->back[start-deep],table->first[0].quotient,unit);""")
    source = _replace(source, "fold(a+b,table->first[0].quotient)", "encode_product(a+b,unit)")
    source = _replace(source, "floor_times(a-b,inverse,q)", "encode_product(a-b,inverse)")
    start = source.index("template<bool Inverse, int Base, int Depth, int Group>")
    end = source.index("template<bool Inverse, int Base>\nPAIR_INLINE ColumnWords layer0", start)
    source = source[:start]+PAIR+source[end:]

    def bind_side(match):
        # The predecessor swaps alternate across the two input groups.
        depth, group, left, right = map(int, match.groups())
        half = 8 >> depth
        assert left//(2*half) == group and right == left+half
        plain_left = "true" if left % half < half//2 else "false"
        return f"column_pair<Inverse,Base,{depth},{group},{plain_left}>(x.r{left},x.r{right},"

    pattern = r"column_pair<Inverse,Base,(\d),(\d)>\(x.r(\d+),x.r(\d+),"
    source, count = re.subn(pattern, bind_side, source)
    assert count == 32
    source = _replace(source, "const Root w = load<Base>(table,start,q);",
                      """const Root w = expand_weight(table->tail[start-deep],table->first[0].quotient,
                                     table->first[unit_slot]);""")
    for i in range(8):
        source = _replace(source, f"split(x[{i}],x[{i+8}],w,q,table->first[0].quotient,false,false);",
                          f"deep_split(x[{i}],x[{i+8}],w,q);")
    assert mode in MODES
    if mode in ("sums", "subtract", "narrow"):
        source = explicit_sums(source)
    if mode == "subtract":
        source = _replace(source, "residual < 0 ? -low : low", "residual < 0 ? low : -low")
        source = _replace(source, "U(y)*U(w.value)+U(oriented::rounded_high(y,w.quotient))",
                          "U(y)*U(w.value)-U(oriented::rounded_high(y,w.quotient))")
        source = _replace(source, "const S residue = S(U(t)*U(nq));",
                          "const S residue = S(U(t)*U(-nq));")
    elif mode in ("mad", "sums"):
        source = _replace(source, "\n    return S(U(y)*U(w.value)+U(oriented::rounded_high(y,w.quotient)));",
                          EXPLICIT_PRODUCT)
    if mode == "narrow":
        start = source.index("PAIR_INLINE void deep_split(")
        end = source.index("template<bool Inverse, int Base>\nPAIR_INLINE ColumnWords layer0", start)
        piece = source[start:end]
        assert piece.count("oriented::rounded_high(") == 13
        source = source[:start]+DECODE+piece.replace("oriented::rounded_high(", "decode_word(")+source[end:]
    return source


if __name__ == "__main__":
    from argparse import ArgumentParser

    if not __debug__:
        raise RuntimeError("enable physical checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=MODES, default="wrapping")
    payload = sources()
    payload[rounded.LAYOUT] = wrapping_layout(payload[rounded.LAYOUT], parser.parse_args().mode)
    with TemporaryDirectory() as tmp:
        replay(Path(tmp), payload)
