"""A local wrapping butterfly and joint output reduction on the physical parity grid."""

from argparse import ArgumentParser
from fractions import Fraction as F
from pathlib import Path
import re
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_discovery_parity_chain import replay
from gfn_discovery_parity_check import output_limit
from gfn_discovery_parity_extremes import role, setup
from gfn_discovery_parity_grid import PRIMES
from gfn_discovery_parity_kernel import rounded, sources
from gfn_discovery_torus_layout import ARITHMETIC, CONSTANTS, DECODE
from gfn_dither_columns_ptx import kernel_bodies
from gfn_five_sources import _replace
from gfn_half_fold_check import K, LIMIT, R, folded_bound
from gfn_pair_connected import COMPILER


MODES = ("compressed", "exact", "joined", "chained")
SPLIT = """
PAIR_INLINE void wrapping_pair(S& a, S& b, Root unit, Root weight, S q) {
    const U x = U(encode_product(a,unit));
    const U y = U(encode_product(b,weight));
    a = oriented::rounded_high(S(x+y),q);
    b = oriented::rounded_high(S(x-y),q);
}
"""
COMPRESSED = """const Root unit = table->first[unit_slot];
        const Root w = expand_weight(table->tail[start-deep],-q,unit);"""
EXACT = """const Root unit = table->first[unit_slot];
        const S t = (start&2) ? table->back[start-deep] : table->tail[start];
        const Root w{t,table->tail[start-deep]};"""


def join_layout(code, chained):
    """Move the signed Montgomery finishes past the two wide linear combinations."""
    begin = code.index("template<bool Negative>\nPAIR_INLINE void square8(")
    end = code.index("PAIR_INLINE int column_lane", begin)
    part = code[begin:end]
    signature = "PAIR_INLINE void square8(S* v, Root w, S q, S nq)"
    part = _replace(part, signature, "PAIR_INLINE void dot8(const S* v, Root w, S q, oriented::I* raw)")
    dots = re.findall(r"    v\[(\d)\] = finish\((.+)\);", part)
    assert [int(i) for i, _ in dots] == list(range(8))
    part = part[:part.index("    const auto finish")]
    for i, expr in dots:
        prefix = f"(Negative ? raw[{i}] : 0) + " if chained else ""
        part += f"    raw[{i}] = {prefix}{expr};\n"
    part += """}

PAIR_INLINE void terminal(S* x, S q, const Bank* table, int start) {
    using oriented::I;
    const Root w = load<deep>(table,start+deep,q);
    const Root inverse = load<deep,true>(table,start,q);
    I positive[8], other[8];
    dot8<false>(x,w,q,positive);
"""
    if chained:
        part += """    #pragma unroll
    for (int i=0; i<8; ++i) other[i] = positive[i];
"""
    part += """    dot8<true>(x+8,w,q,other);
    #pragma unroll
    for (int i=0; i<8; ++i) {
"""
    if chained:
        part += """        const I sum = other[i];
        const I difference = 2*positive[i]-sum;
"""
    else:
        part += """        const I sum = positive[i]+other[i];
        const I difference = positive[i]-other[i];
"""
    part += """        x[i] = fold(oriented::finish(sum,q),-q);
        x[i+8] = floor_times(oriented::finish(difference,q),inverse,q);
    }
}
"""
    return code[:begin]+part+code[end:]


def layout(code, mode, *, narrow=True):
    assert mode in MODES
    marker = "inline void make_roots(Bank* bank, U q) {"
    constants = CONSTANTS.split("// Preserve")[0]+"constexpr int unit_slot = 2+2*root_rows;\n"
    constants += "static_assert(unit_slot < single_capacity);\n"+CONSTANTS[CONSTANTS.index("// For wrapping"):]
    code = _replace(code, marker, constants+"\n"+marker)
    code = _replace(code, "    bank->first[1] = out[1];", """    bank->first[1] = out[1];
    bank->first[unit_slot] = wrapping_root(oriented::encode(1,q),q);""")
    if mode != "compressed":
        code = _replace(code, "bank->tail[i] = out[deep+i].quotient;",
                        "bank->tail[i] = wrapping_root(out[deep+i],q).quotient;")
    start = code.index("PAIR_INLINE S half_fold(")
    split = SPLIT
    if narrow:
        split = DECODE + SPLIT.replace("oriented::rounded_high(", "decode_word(")
    code = code[:start]+ARITHMETIC.split("PAIR_INLINE U correction")[0]+split+code[start:]
    code = _replace(code, "const Root w = load<Base>(table,start,q);",
                    COMPRESSED if mode == "compressed" else EXACT)
    for i in range(8):
        code = _replace(code, f"split(x[{i}],x[{i+8}],w,q,table->first[0].quotient,false,false);",
                        f"wrapping_pair(x[{i}],x[{i+8}],unit,w,q);")
        code = _replace(code, f"half_fold(v[{i}],nq)", f"v[{i}]")
    if mode in ("joined", "chained"):
        code = join_layout(code, mode == "chained")
    return code


def variant(base, mode, *, narrow=True):
    data = base.copy()
    data[rounded.LAYOUT] = layout(data[rounded.LAYOUT], mode, narrow=narrow)
    return data


def ranges():
    slacks = []
    peaks = [0]*7
    assert len(PRIMES) == 64
    for q in PRIMES:
        h = q//2
        pad = max(q-K, 2*(K-q))

        def weighted(x):
            return (LIMIT*q+x*h)//R

        def corrected(x):
            return q+pad+(x*h+R-1)//R

        radius = q
        for d in range(17):
            radius = corrected(radius) if d & 1 else radius+weighted(radius)
            assert radius < LIMIT
        exact = F(1, 2)+F(radius, 2*R)
        low = F(1, 2)+F(h, 2*R)
        compressed = F(1, 2)+F(radius, R)*low
        assert exact <= compressed and F(LIMIT, q) > low
        slacks.append((F(LIMIT, q)-exact-compressed, F(LIMIT, q)-2*exact, q))
        assert slacks[-1][0] > 0

        # All decoded terminal inputs are centered, even for the smallest fields.
        z = weighted(h)
        dot = max((i+1)*h*h+(7-i)*h*z for i in range(8))
        assert 2*h < LIMIT and 2*dot+LIMIT*q < 1 << 63
        raw = (dot+LIMIT*q)//R
        separate = raw+folded_bound(raw, q)
        joined = (2*dot+LIMIT*q)//R
        assert max(separate, joined) < LIMIT
        inverse = q+2*max(pad, (q+3)//4)
        assert inverse < LIMIT
        top = inverse
        for _ in range(8):
            restored = corrected(inverse)
            inverse = restored+weighted(restored)
            top = max(top, restored, inverse)
        assert top < LIMIT and output_limit(q) < q
        peaks = list(map(max, peaks, [radius, z, 2*dot, separate, joined, top, output_limit(q)]))
    print("Minimum decode margins and fields, compressed then exact",
          [min((float(t[j]), t[2]) for t in slacks) for j in (0, 1)])
    print("Caps at split, wrapped, joined dot, separate, joined, later inverse, carry", peaks)


def local(folder, base, *, narrow):
    # Give each generated header a distinct namespace to compare exact representatives.
    for mode in MODES:
        generated = layout(base[rounded.LAYOUT], mode, narrow=narrow)
        header = generated.replace("namespace pair_transform", "namespace "+mode)
        (folder/(mode+".cuh")).write_text(header)
    for name in (rounded.ARITHMETIC, "gfn_dither_ntt.h"):
        (folder/name).write_text(base[name])
    binary = folder/"term"
    run([*COMPILER, "-I", folder, Path(__file__).with_suffix(".cpp"), "-o", binary],
        check=True, timeout=40)
    run([binary], input=" ".join(map(str, PRIMES)), text=True, check=True, timeout=50)


def ptx(folder, base, *, narrow):
    reference = {}
    for mode in ("control", *MODES):
        setup(folder, base if mode == "control" else variant(base, mode, narrow=narrow))
        current = {}
        for name, _, ops in kernel_bodies(folder, "#include <square.cu>\n"):
            current[role(name)] = ops
        assert len(current) == 7
        middle = current.pop("middle")
        if mode == "control":
            reference = current
        assert current == reference
        assert not any(op.startswith(("bra", "call")) for op in middle)
        reads = {op: n for op, n in middle.items() if op.startswith("ld.global")}
        print(mode, "PTX sites, barriers, global loads", middle.total(), middle["bar.sync"], reads)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic and compiler checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("task", choices=("local", "ptx", "chain"))
    cli.add_argument("--mode", choices=MODES, default="joined")
    cli.add_argument("--initial", action="store_true", help="Omit the device decoder move")
    args = cli.parse_args()
    payload = sources()
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        if args.task == "chain":
            replay(root, variant(payload, args.mode, narrow=not args.initial))
        elif args.task == "ptx":
            ptx(root, payload, narrow=not args.initial)
        else:
            ranges()
            local(root, payload, narrow=not args.initial)
