"""Center the 17 outer layers and merge a weighted product into both adjacent outputs."""

from argparse import ArgumentParser
from pathlib import Path
import re
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_carry_center_back import joins
from gfn_discovery_parity_chain import replay
from gfn_discovery_parity_extremes import role, setup
from gfn_discovery_parity_grid import PRIMES
from gfn_discovery_parity_kernel import rounded, sources
from gfn_discovery_terminal_bridge import layout
from gfn_dither_columns_ptx import kernel_bodies
from gfn_five_sources import _replace
from gfn_pair_connected import COMPILER


MODES = ("cached", "folded", "parallel")
FOLLOWUP = ("wide", "skipped", "mixed")
CENTER = """
PAIR_INLINE U center_plain(U value, S nq) {
    return value+U(oriented::rounded_high(S(value),4))*U(nq);
}
struct Outputs {
    U sum, difference;
};
"""

FOLDED = """
template<bool NegativeSum>
PAIR_INLINE Outputs pair_outputs(U x, S y, Root w, S q, S nq) {
    const U h = U(oriented::rounded_high(y,w.quotient));
    const U partial = x+U(y)*U(w.value);
    const U sum = NegativeSum ? h*U(q)-partial : partial+h*U(nq);
    return {sum,NegativeSum ? x+x+sum : x+x-sum};
}
"""

PREPARE = """
    // Only the outer 17 layers use the preconditioned low multiplier.
    // The deep selector and both ordinary octet directions keep their layout.
    for (int i=1; i<deep; ++i) out[i].value = S(U(out[i].value)*(2u-q));
    for (int i=length; i<pitch; ++i) out[i].value = S(U(out[i].value)*(2u-q));
"""

PARALLEL = """
PAIR_INLINE U pending(S y, Root w) {
    return U(y)*U(w.value)-U(oriented::rounded_high(y,w.quotient));
}

template<bool NegativeSum>
PAIR_INLINE Outputs pair_outputs(U x, S y, Root w, S q, S nq) {
    const U p = pending(y,w);
    const U sum = NegativeSum ? p*U(nq)-x : x+p*U(q);
    return {sum,x+p*U(nq)};
}
"""

COLUMN = """
template<bool Inverse, int Base, int Depth, int Group>
PAIR_INLINE void column_pair(S& a, S& b, S q, const Bank* table, Root w) {
    const S nq = table->first[0].quotient;
    if constexpr (Inverse) {
        static_assert(Base==1);
        const S delta = S(U(b)-U(a));
        a = S(center_plain(U(a)+U(b),nq));
        b = complete(delta,w,q);
    } else {
        constexpr bool reverse = Depth>=2 && (Group&2);
        const U input = U(reverse ? b : a);
        const S other = reverse ? a : b;
        const U plain = Base==1 || (Depth&1) ? input : center_plain(input,nq);
        const auto pair = pair_outputs<reverse>(plain,other,w,q,nq);
        a = S(reverse ? pair.difference : pair.sum);
        b = S(reverse ? pair.sum : pair.difference);
    }
}
"""


def fused_inverse():
    """Keep a weighted child pending until its sibling's plain word is known."""
    body = ["const S nq = w->first[0].quotient;"]
    words = [None]*16
    for d in reversed(range(4)):
        body.append(f"const auto row{d} = layer_roots<true,Base,{d}>(w,start);")
        for group, i, j in joins(d):
            tag = f"{d}_{i}"
            left_minus_right = d < 2 or group&1
            if d == 3:
                a, b = f"U(x.r{i})", f"U(x.r{j})"
                total = f"{a}+{b}-(Base==8192 ? U(q) : 0u)"
                delta = f"{a}-{b}" if left_minus_right else f"{b}-{a}"
            else:
                plain, weighted = words[i], words[j]
                if plain[1] is not None:
                    plain, weighted = weighted, plain
                    left_minus_right = not left_minus_right
                assert plain[1] is None and weighted[1] is not None
                body.append(f"const auto pair{tag} = pair_outputs<false>("
                            f"{plain[0]},{weighted[0]},{weighted[1]},q,nq);")
                total = f"pair{tag}.sum"
                delta = f"pair{tag}.difference" if left_minus_right else f"0u-pair{tag}.difference"
            centered = f"center_plain({total},nq)" if d&1 else total
            body.append(f"const U p{tag} = {centered};")
            body.append(f"const S y{tag} = S({delta});")
            p, t = (j, i) if group&1 else (i, j)
            words[p] = (f"p{tag}", None)
            words[t] = (f"y{tag}", f"row{d}.group[{group}]")
    for i, (value, root) in enumerate(words):
        result = f"complete({value},{root},q)" if root else f"S({value})"
        body.append(f"x.r{i} = {result};")
    body.append("return x;")
    return "\n".join("        "+line for line in body)


def cache_roots(header):
    # Force both ordinary operands through registers before choosing one.
    # The terminal function consumes the same two adjacent planes.
    return _replace(header, "const S t = (start&2) ? table->back[start-deep] : table->tail[start];",
                    """S natural = table->tail[start];
        S reciprocal = table->back[start-deep];
#if defined(__CUDA_ARCH__)
        asm("mov.b32 %0, %0;" : "+r"(natural));
        asm("mov.b32 %0, %0;" : "+r"(reciprocal));
#endif
        const S t = (start&2) ? reciprocal : natural;""")


def followup(header, mode):
    from gfn_skip_bias_scout import install as negative
    from gfn_skip_butterfly_scout import install as skipped, inverse

    if mode == "wide":
        centered = transform(header, "folded")
        return _replace(centered, "    return value+U(oriented::rounded_high(S(value),4))*U(nq);",
                        """#if defined(__CUDA_ARCH__)
    oriented::I total;
    asm("mad.wide.s32 %0, %1, 4, %2;" : "=l"(total)
        : "r"(S(value)), "l"(oriented::I(1)<<31));
    return value+U(total>>32)*U(nq);
#else
    return value+U(oriented::rounded_high(S(value),4))*U(nq);
#endif""")
    partial = negative(skipped(transform(header, "cached")))
    if mode == "skipped":
        return inverse(partial)
    assert mode == "mixed"
    centered = transform(header, "folded")
    split = partial[partial.index("PAIR_INLINE void split("):partial.index("template<bool Last>")]
    begin = centered.index("        constexpr bool reverse = Depth>=2")
    end = centered.index("    }\n}", begin)
    centered = centered[:begin]+"""        split(a,b,w,q,nq,Depth>=2 && (Group&2),Base==1 || (Depth&1));
"""+centered[end:]
    return _replace(centered, CENTER, split+CENTER)


def transform(header, mode):
    if mode in FOLLOWUP:
        return followup(header, mode)
    assert mode in MODES
    header = cache_roots(layout(header, "chained"))
    if mode == "cached":
        return header
    if mode == "parallel":
        marker = "    bank->first[0] = out[0];"
        header = _replace(header, marker, PREPARE+marker)
        pair = PARALLEL
        finish = "S(pending(y,w)*U(q))"
    else:
        pair = FOLDED
        finish = "oriented::times(y,w,q)"
    complete = "PAIR_INLINE S complete(S y, Root w, S q) { return "+finish+"; }\n"
    begin = header.index("PAIR_INLINE void split(")
    end = header.index("PAIR_INLINE S encode_product(", begin)
    header = header[:begin]+CENTER+pair+complete+header[end:]
    begin = header.index("template<bool Inverse, int Base, int Depth, int Group>")
    end = header.index("template<bool Inverse, int Base>\nPAIR_INLINE ColumnWords layer0", begin)
    header = header[:begin]+COLUMN+header[end:]
    start = header.index("    if constexpr (Levels==4 && Inverse) {")
    end = header.index("\n    return x;", start)
    return header[:start]+"""    if constexpr (Levels==4 && Inverse) {
"""+fused_inverse()+"""
    } else {
        x = layer0<Inverse,Base>(x,q,w,start);
        if constexpr (Levels==4) {
            x = layer1<Inverse,Base>(x,q,w,start);
            x = layer2<Inverse,Base>(x,q,w,start);
            x = layer3<Inverse,Base>(x,q,w,start);
        }
    }"""+header[end:]


def variant(base, mode):
    data = base.copy()
    data[rounded.LAYOUT] = transform(data[rounded.LAYOUT], mode)
    return data


def local(folder, base):
    for name in ("reference", "folded", "parallel", "skipped"):
        header = base[rounded.LAYOUT]
        if name != "reference":
            header = transform(header, name)
        (folder/(name+".cuh")).write_text(header.replace("namespace pair_transform", "namespace "+name))
    for name in (rounded.ARITHMETIC, "gfn_dither_ntt.h"):
        (folder/name).write_text(base[name])
    binary = folder/"centered"
    run([*COMPILER, "-I", folder, Path(__file__).with_suffix(".cpp"), "-o", binary],
        check=True, timeout=60)
    run([binary], input=" ".join(map(str, PRIMES)), text=True, check=True, timeout=75)


def ptx(folder, base):
    for mode in ("control", *MODES):
        setup(folder, base if mode == "control" else variant(base, mode))
        kernels = {}
        for name, _, ops in kernel_bodies(folder, "#include <square.cu>\n"):
            assert not any(re.match(r"(call|ld\.local|st\.local)", op) for op in ops)
            kernels[role(name)] = ops.total()
        assert len(kernels) == 7
        print(mode, kernels)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic and compiler checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("task", choices=("local", "ptx", "chain"))
    cli.add_argument("--mode", choices=MODES+FOLLOWUP, default="folded")
    args = cli.parse_args()
    payload = sources()
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        if args.task == "chain":
            replay(root, variant(payload, args.mode))
        elif args.task == "ptx":
            ptx(root, payload)
        else:
            local(root, payload)
