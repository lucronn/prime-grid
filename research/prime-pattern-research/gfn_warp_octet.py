"""Local signed GFN comparison of direct eight-term and four-term terminals."""

from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory

import gfn_warp_quartet as quartet
from gfn_five_sources import _replace
from gfn_warp_exchange import EXTRA, RUNTIME, WARP, kernels, rounded


ROOTS = """
    for (int i=0; i<deep; ++i) {
        const U natural = powers[deep+i];
        const U inverse = q-powers[2*deep-1-i];
        bank->tail[3*deep+i] = oriented::encode(natural,q).quotient;
        bank->back[i] = oriented::encode(inverse,q).quotient;
    }
"""


def terms(k):
    """Represent each off-diagonal contribution once, doubling the smaller index."""
    for i in range(8):
        j = (k-i) % 8
        if i <= j:
            yield i, j, i+j >= 8


def terminal():
    lines = [
        "template<bool Negative>",
        "PAIR_INLINE void square8(S* v, Root w, S q) {",
        "    using oriented::I;",
        "    const S x0 = oriented::center(oriented::reduce(v[0],q),q);",
    ]
    for i in range(1, 8):
        lines.append(f"    const S x{i} = oriented::center(v[{i}],q);")
    for j in range(4, 8):
        lines.append(f"    const S z{j} = oriented::times(Negative ? -x{j} : x{j},w,q);")
    lines += [
        "    const auto finish = [&](I value) {",
        "        const S z = oriented::finish(value,q);",
        "        if constexpr (Negative) return oriented::center(z,q);",
        "        return oriented::reduce(z,q);",
        "    };",
    ]
    for k in range(8):
        row = []
        for i, j, wrapped in terms(k):
            first = f"x{i}" if i == j else f"2*x{i}"
            second = f"z{j}" if wrapped else f"x{j}"
            row.append(f"I({first})*{second}")
        lines.append(f"    v[{k}] = finish("+" + ".join(row)+");")
    lines += [
        "}",
        "",
        "PAIR_INLINE void terminal(S* x, S q, const Bank* table, int start) {",
        "    const Root w = load<deep>(table,start+3*deep,q);",
        "    square8<false>(x,w,q);",
        "    square8<true>(x+8,w,q);",
        "    const Root inverse = load<deep,true>(table,start,q);",
        "    #pragma unroll",
        "    for (int i=0; i<8; ++i) {",
        "        const S a = x[i], b = x[i+8];",
        "        x[i] = oriented::center(a+b,q);",
        "        x[i+8] = oriented::times(a-b,inverse,q);",
        "    }",
        "}",
        "",
    ]
    return "\n".join(lines)


def layout():
    source = _replace(quartet.layout(), quartet.PARENT_ROOTS, ROOTS)
    source = _replace(source, quartet.TERMINAL, terminal())
    source = _replace(source, "0,forward_mask(start));", "0,(start&2)*4);")
    source = _replace(source, "inverse_mask(start),0);", "0,0);")
    source = _replace(source, "run<false,2,131072>", "run<false,1,131072>")
    return _replace(source, "    run<true,2,131072>(x,q,table,start);\n", "")


def bounds():
    """Check every partial numerator by absolute summation, in units of q²."""
    weights = [Fraction(1, 2)]+[Fraction(3, 4)]*7
    maxima = []
    for k in range(8):
        limit = 0
        count = 0
        for i, j, wrapped in terms(k):
            assert not wrapped or j >= 4
            copies = 1 if i == j else 2
            count += copies
            limit += copies*weights[i]*(Fraction(17, 28) if wrapped else weights[j])
        assert count == 8
        maxima.append(limit)
    assert max(maxima) == Fraction(33, 8)
    for q in quartet.FIELDS:
        assert 7*q < 2**33
        assert 47*q < 28*2**31 and 33*q*q < 8*2**63
    print("Absolute numerator bounds", *map(str, maxima))


def orientation():
    """Check the shortened split against direct reduction modulo X^16−W²."""
    from random import Random

    rng = Random(20261221)
    checked = 0
    for q in quartet.FIELDS:
        for index in range(32):
            w = rng.randrange(2, q)
            inverse = pow(w, -1, q)
            x = [rng.randrange(q) for _ in range(16)]
            reverse = bool(index & 2)
            root = inverse if reverse else w
            a, b = x[:8], x[8:]
            if reverse:
                a, b = b, a
            children = []
            for sign in (1, -1):
                v = [(u+sign*root*t) % q for u, t in zip(a, b, strict=True)]
                child = []
                for k in range(8):
                    total = sum((1 if i == j else 2)*v[i]*v[j]*(sign*w if wrapped else 1)
                                for i, j, wrapped in terms(k))
                    child.append(total % q)
                children.append(child)
            plus, minus = children
            actual = [(u+v) % q for u, v in zip(plus, minus, strict=True)]
            actual += [(u-v)*inverse % q for u, v in zip(plus, minus, strict=True)]
            expected = [0]*16
            for i, u in enumerate(x):
                for j, v in enumerate(x):
                    wrap, k = divmod(i+j, 16)
                    expected[k] += u*v*(w*w if wrap else 1)
            scale = 2*inverse*inverse if reverse else 2
            assert actual == [y*scale % q for y in expected]
            checked += 1
    print("Direct length-16 orientation comparisons", checked)


def host_source():
    code = _replace(quartet.host_source(), "const int t = lane/Stride;",
                    "if constexpr (Stride==1) return Forward ? (lane&2)*4 : 0;\n"
                    "    const int t = lane/Stride;")
    code = _replace(code, "run<false,2,131072>", "run<false,1,131072>")
    code = _replace(code, "            detail::run<true,2,131072>(x[lane].data(),q,w,start);\n", "")
    code = _replace(code, "W(length/2)*", "W(length/4)*")
    return code.replace("tail[4*deep+", "tail[3*deep+")


def compare(folder):
    (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA)
    (folder/rounded.ARITHMETIC).write_text(rounded.arithmetic())
    for name, source in (("quartet", quartet.layout()), ("octet", layout())):
        (folder/rounded.LAYOUT).write_text(source)
        total = 770*8257*256
        for kernel, ops in kernels(folder, "#include <gfn_pair_transform.cuh>\n"):
            middle = "middle" in kernel
            assert ops["bar.sync"] == (2 if middle else 1)
            assert ops["bar.warp.sync"] == (2 if middle else 0)
            total += sum(ops.values())*len(quartet.FIELDS)*(quartet.N//16)
            if middle:
                assert ops["ld.global.b32"] == (25 if name == "quartet" else 20)
                print(name, "middle", sum(ops.values()), "global loads", ops["ld.global.b32"])
        if name == "quartet":
            assert total == 8_954_806_784
            prior = total
        print(name, "whole step", total, "reduction %", 100*(1-total/prior))
    assert 200*total <= 199*prior


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    bounds()
    orientation()
    with TemporaryDirectory() as folder:
        compare(Path(folder))
        quartet.check(Path(folder), host_program=host_source, omitted_scale=4)
