"""Measure and verify biased high-product butterflies in the vector octet GFN square."""

from argparse import ArgumentParser
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory

from gfn_dither_columns_ptx import kernel_bodies
from gfn_five_sources import _replace
import gfn_warp_vector as vector
from gfn_warp_vector import EXTRA, RUNTIME, WARP, octet, quartet, rounded


# Interpret a and b as signed. The low word of every difference uses
# unsigned arithmetic because either product alone can overflow.
PRODUCTS = """
PAIR_INLINE S fold(S a, S q) {
    return S(U(a)-U(a>>30)*U(q));
}

PAIR_INLINE S floor_times(S b, Root root, S q) {
    const S h = oriented::high(b,root.quotient);
    return S(U(b)*U(root.value)-U(h)*U(q));
}

PAIR_INLINE S lift_negative(S a, S q) {
    return a+(a<0 ? q : 0);
}

PAIR_INLINE void split(S& a, S& b, Root root, S q, bool reverse, bool cheap) {
    const S input = reverse ? b : a;
    const S x = cheap ? lift_negative(input,q) : fold(input,q);
    const S y = floor_times(reverse ? a : b,root,q);
    const S sum = (x-q)+y;
    const S difference = x-y;
    a = reverse ? difference : sum;
    b = reverse ? -sum : difference;
}

template<bool Last>
PAIR_INLINE void join(S& a, S& b, Root root, S q, bool swap, bool direct, bool cheap) {
    // The low word of a+b alone could represent a negative signed integer.
    const S sum = S(U(a)+U(b)-U(q));
    const S delta = direct || swap ? a-b : b-a;
    const S plain = Last ? oriented::reduce(sum,q) : (cheap ? lift_negative(sum,q) : fold(sum,q));
    const S weighted = Last ? oriented::times(delta,root,q) : floor_times(delta,root,q);
    a = swap ? weighted : plain;
    b = swap ? plain : weighted;
}
"""


def layout(*, forward=False, inverse=False, masks=None):
    """Keep the recovery scale, stored roots and shared-memory masks of the vector octet."""
    source = vector.layout(octet.layout())
    anchor = "template<bool Inverse, int Levels, int Base>\nPAIR_INLINE void run"
    source = _replace(source, anchor, PRODUCTS+"\n"+anchor)

    # The array run is used in the middle. The named column run also
    # handles the final level, where carry expects symmetric signed words.
    start = source.index("                if constexpr (Inverse) {", source.index(anchor))
    end = source.index("\n            }", start)
    # The final forward length-one run still needs the tight two-sided bound.
    quick_split = "Levels==4 && !(depth&1)" if forward else "false"
    quick_join = "depth&1" if inverse else "false"
    if masks is not None:
        quick_split = f"({masks[0]} & (Base<<depth))!=0"
        quick_join = f"({masks[1]} & (Base<<depth))!=0"
    source = source[:start]+f"""                if constexpr (Inverse) join<Base==1>(a,b,w,q,swap,direct,{quick_join});
                else split(a,b,w,q,!direct && reverse,{quick_split});"""+source[end:]
    start = source.index("    if constexpr (Inverse && direct) {")
    end = source.index("\n}", start)
    if masks is None:
        quick_split = "!(Depth&1)" if forward else "false"
        quick_join = "Depth&1" if inverse else "false"
    else:
        quick_split = quick_split.replace("depth", "Depth")
        quick_join = quick_join.replace("depth", "Depth")
    source = source[:start]+f"""    if constexpr (Inverse) join<Base==1>(a,b,w,q,swap,direct,{quick_join});
    else split(a,b,w,q,!direct && reverse,{quick_split});"""+source[end:]

    source = _replace(source, "oriented::center(oriented::reduce(v[0],q),q)",
                      "oriented::center(v[0],q)")
    source = _replace(source, "return oriented::reduce(z,q);", "return z;")
    source = _replace(source, "x[i] = oriented::center(a+b,q);", "x[i] = fold(a+b,q);")
    return _replace(source, "x[i+8] = oriented::times(a-b,inverse,q);",
                    "x[i+8] = floor_times(a-b,inverse,q);")


def bounds():
    """Enumerate the exact piecewise-linear extrema and bound every octet accumulator."""
    K, R = 1 << 30, 1 << 32
    weights = []
    for k in range(8):
        bound = 0
        for i, j, wrap in octet.terms(k):
            copies = 1 if i == j else 2
            bound += copies*(Fraction(2, 7) if wrap else Fraction(1, 4))
        weights.append(bound)
    assert max(weights) == Fraction(9, 4)
    worst = 0
    for q in quartet.FIELDS:
        assert 7*q < 2*R and 7*q < 8*K and 16*K < 17*q
        for d in range(-2, 2):
            for a in (d*K, (d+1)*K-1):
                x = a-q*(a >> 30)
                assert -q < 8*x < 9*q
                worst = max(worst, abs(Fraction(x, q)-Fraction(1, 2)))
        assert 3*q < R
        assert 9*q*q < 4*(1 << 63)
        assert Fraction(1, 2)+Fraction(9*q, 4*R) < Fraction(8, 7)
        assert 23*q < 14*(R//2)
    print("Fields, fold endpoints, maximum |fold/q-1/2|", len(quartet.FIELDS),
          8*len(quartet.FIELDS), float(worst))
    print("Numerator magnitude bounds in q squared", *map(str, weights))


def forward_witness():
    """Trace the 13 ancestors of the first output on a legal sparse field vector."""
    q = quartet.FIELDS[0]
    root = 555015916
    assert pow(root, quartet.N//2, q) == q-1
    # Only indices divisible by 256 contribute to this part of the network.
    data = [0]*8192
    data[0] = q-1
    for bit, value in enumerate((2990, 2815, 3457, 1224735995, 2681, 1224735860, 1490,
                                 1224734294, 716, 1224733163, 43, 1224734065, -1224734823)):
        data[1 << bit] = value
    assert max(map(abs, data)) < q
    K = 1 << 30
    R = 4*K
    for all_cheap in (False, True):
        values = data
        for layer in range(13):
            w = pow(root, 1 << (19-layer), q)
            w = w if 2*w < q else w-q
            t = (w*R+q//2)//q
            cheap = all_cheap or layer == 0 or layer % 2 == 1
            next_values = []
            half = len(values)//2
            for a, b in zip(values[:half], values[half:], strict=True):
                if cheap:
                    x = a+q if a < 0 else a
                else:
                    x = a-(a//K)*q
                y = b*w-q*((b*t)//R)
                assert -2*K <= x-y < 2*K
                result = x+y-q
                if all_cheap and layer == 12:
                    assert result >= 2*K and (result-R) % q != result % q
                else:
                    assert -2*K <= result < 2*K
                next_values.append(result)
            values = next_values
        print("All cheap", all_cheap, "forward output", values[0])


def optimal_masks():
    """A Base at level i equals 2**i. Bit zero of inverse stays clear for the final join."""
    from gfn_floor_masks import optimum

    forward = optimum(6, False).mask
    inverse = optimum(6, True).mask
    assert len(forward) == 18 and len(inverse) == 16
    split_mask = sum(1 << i for i, fold in enumerate(forward) if fold == "A")
    join_mask = sum(1 << (16-i) for i, fold in enumerate(inverse) if fold == "A")
    print("Optimal forward and inverse", forward, inverse, hex(split_mask), hex(join_mask))
    return split_mask, join_mask


def compare(folder, alternating, optimal):
    (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA)
    (folder/rounded.ARITHMETIC).write_text(rounded.arithmetic())
    controls = {}
    totals = {}
    variants = {"rounded": vector.layout(octet.layout()), "floor": layout()}
    if alternating:
        variants.update(forward=layout(forward=True), inverse=layout(inverse=True),
                        both=layout(forward=True, inverse=True))
    if optimal:
        variants["optimal"] = layout(masks=optimal_masks())
    low = {}
    for mode, source in variants.items():
        (folder/rounded.LAYOUT).write_text(source)
        total = 770*8257*256
        low[mode] = 0
        for name, body, ops in kernel_bodies(folder, "#include <gfn_pair_transform.cuh>\n"):
            middle = "middle" in name
            label = "middle" if middle else ("inverse" if "ILb1E" in name else "forward")
            memory = {k: v for k, v in ops.items() if k.startswith(("ld.", "st.", "bar.", "shfl."))}
            if mode == "rounded":
                controls[label] = memory
            else:
                assert controls[label] == memory
            count = sum(ops.values())
            total += count*len(quartet.FIELDS)*(quartet.N//16)
            low[mode] += ops["mul.lo.s32"]
            products = {k: v for k, v in ops.items() if k.startswith(("mul.", "mad."))}
            print(mode, label, count, "product instructions", sum(products.values()), products)
            if middle:
                vector.live_profile(body, count)
        assert len(controls) == 3
        totals[mode] = total
        print(mode, "whole step, low products, saved %", total, low[mode], 100*(1-total/totals["rounded"]))
    assert totals["rounded"] == 8_634_728_960 and 100*totals["floor"] <= 98*totals["rounded"]
    if alternating:
        assert 5*(low["both"]-low["rounded"]) <= 3*(low["floor"]-low["rounded"])
        assert 100*totals["both"] <= 96*totals["rounded"]
    if optimal:
        assert low["both"]-low["optimal"] == 40
        assert totals["optimal"] <= totals["both"]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic assertions")
    cli = ArgumentParser(description=__doc__, allow_abbrev=False)
    cli.add_argument("--static", action="store_true")
    cli.add_argument("--alternating", action="store_true")
    cli.add_argument("--optimal", action="store_true")
    args = cli.parse_args()
    bounds()
    forward_witness()
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        compare(folder, args.alternating or args.optimal, args.optimal)
        if not args.static:
            quartet.check(folder, host_program=lambda: vector.host_source(octet.host_source()),
                          omitted_scale=4)
