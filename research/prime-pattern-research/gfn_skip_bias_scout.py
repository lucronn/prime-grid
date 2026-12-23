"""Compare exact low-word signs and common high addends on corrected splits."""

from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
import re
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_five_sources import _replace


ORIGINAL = """    const S x = fold(input,nq);
    const S y = floor_times(other,root,q);
    const S sum = (x-q)+y;
    const S difference = x-y;
    a = reverse ? difference : sum;
    b = reverse ? -sum : difference;"""


HIGH = """PAIR_INLINE S shifted_high(S a, S b, oriented::I addend) {
    oriented::I total;
#if defined(__CUDA_ARCH__)
    asm("mad.wide.s32 %0, %1, %2, %3;" : "=l"(total) : "r"(a), "r"(b), "l"(addend));
#else
    total = oriented::I(a)*b+addend;
#endif
    return S(total>>32);
}

"""


FUNNEL = """PAIR_INLINE U twice_plus_one(U x, S nq) {
    // -q has high bit one in every field.
#if defined(__CUDA_ARCH__)
    return __funnelshift_l(U(nq),x,1);
#else
    return x+x+(U(nq)>>31);
#endif
}

"""


NATIVE = """PAIR_INLINE S shifted_high(S a, S b, oriented::I addend) {
    return S((oriented::I(a)*b+addend)>>32);
}

"""


def install(source: str, *, biased=False, common=False, upper=False, funnel=False,
            reverse=False, native=False) -> str:
    """Keep both signed outputs exact, including the zero-remainder case."""
    if reverse and (not funnel or biased):
        raise ValueError("reverse selects the funnel instead of a reverse sign variant")
    if funnel:
        common = upper = True
    if biased:
        partial = "U(other)*U(root.value)-U(q)"
        first, second = "x+z-U(q)", "z-x"
        meaning = "q-y"
    else:
        partial = "U(other)*U(root.value)"
        first, second = "x+z", "U(q)-x+z"
        meaning = "-y"
    replacement = f"""    if (reverse) {{
        const U x = U(fold(input,nq));
        const S h = oriented::high(other,root.quotient);
        const U partial = {partial};
        const U z = U(h)*U(q)-partial;  // {meaning} after the original floor.
        a = S({first});
        b = S({second});
        return;
    }}
    const S x = fold(input,nq);
    const S y = floor_times(other,root,q);
    a = (x-q)+y;
    b = x-y;"""
    if common:
        marker = "PAIR_INLINE void split("
        high = NATIVE if native else HIGH
        source = _replace(source, marker, high+(FUNNEL if funnel else "")+marker)
        # q*c == c, q*(1-c) == c+1 in low words, where c=(q-1)/2.
        correction = "1-(q>>1)" if upper else "q>>1"
        final = "plain+plain-difference+1u" if upper else "plain+plain+~difference"
        if funnel:
            final = "twice_plus_one(plain,nq)-difference"
        ordinary = f"""    const oriented::I addend = oriented::I({correction})*(oriented::I(1)<<32);
    const S j = shifted_high(input,4,addend);
    const S h = shifted_high(other,root.quotient,addend);
    const U plain = U(input)+U(j)*U(nq);
    const U partial = U(other)*U(root.value)-plain;
    const U difference = U(h)*U(q)-partial;
    a = S({final});
    b = S(difference);"""
        reversed_split = replacement[:replacement.index("    const S x = fold(")]
        if reverse:
            reversed_split = """    if (reverse) {
        const oriented::I addend = oriented::I(q>>1)*(oriented::I(1)<<32);
        const S j = shifted_high(input,4,addend);
        const S h = shifted_high(other,root.quotient,addend);
        const U negated = U(j)*U(q)-U(input);
        const U partial = U(other)*U(root.value)+negated;
        const U difference = U(h)*U(q)-partial;
        a = S(difference);
        b = S(twice_plus_one(negated,nq)+difference);
        return;
    }
"""
        replacement = reversed_split+ordinary
    elif upper or native:
        raise ValueError("the upper bias and native high helper require the common high addend")
    return _replace(source, ORIGINAL, replacement)


HOST = r"""
#include <cstdio>
#include <cstdlib>
#include <gfn_pair_transform.cuh>
using namespace oriented;

VARIANTS

static pair_transform::Bank bank;
static U seed = 20261221;
static int outputs = 0, damaged = 0;

void check(S x, S b, Root root, S q, bool reverse) {
    S left = reverse ? b : x;
    S right = reverse ? x : b;
    S a = left, d = right;
    pair_transform::detail::split(a,d,root,q,-q,reverse,false);
    using Fn = decltype(&pair_transform::detail::split);
    const Fn variants[] = {CALLS};
    for (Fn fn : variants) {
        S u = left, v = right;
        fn(u,v,root,q,-q,reverse,false);
        if (u!=a || v!=d) {
            std::fprintf(stderr,"Mismatch x=%d b=%d w=%d q=%d reverse=%d\n",
                         x,b,root.value,q,int(reverse));
            std::exit(1);
        }
        outputs += 2;
    }
    // Dropping the complement correction always changes one word by one.
    const U plain = U(pair_transform::detail::fold(x,-q))-U(q/2);
    const U wrong = plain+plain-U(reverse ? a : d);
    const U sum = reverse ? 0u-U(d) : U(a);
    if (wrong!=sum+1u) std::exit(2);
    ++damaged;
}

template<int Base>
void sweep(S q) {
    constexpr S limit = 2141433635;
    constexpr S k = 1<<30;
    constexpr S edges[] = {-limit,-k-1,-k,-k+1,-1,0,1,k-1,k,k+1,limit};
    auto next = []() {
        seed = seed*1664525u+1013904223u;
        return S(I(seed%(2u*limit+1))-limit);
    };
    for (int start=Base; start<2*Base; ++start) {
        auto layer = pair_transform::detail::layer_roots<false,Base,2>(&bank,start);
        for (int i=0; i<4; ++i) {
            const Root root = layer.group[i];
            for (int j=0; j<11; ++j) {
                check(edges[j],edges[(start+i+j)%11],root,q,i>=2);
            }
            const S x = next();
            check(x,next(),root,q,i>=2);
        }
    }
}

int main() {
    for (S q : primes) {
        pair_transform::detail::make_roots(&bank,q);
        sweep<2>(q);
        sweep<32>(q);
        sweep<512>(q);
        sweep<8192>(q);
        // Moving the negation inside a floor fails at exact divisibility.
        const Root root = encode(1,q);
        for (S b : {-(1<<30),0,1<<30}) {
            const S y = pair_transform::detail::floor_times(b,root,q);
            const S negated = pair_transform::detail::floor_times(-b,root,q);
            if (negated!=-y || negated==q-y) return 3;
            check(0,b,root,q,true);
        }
    }
    std::printf("Signed outputs %d, rejected off-by-one controls %d, exact floor controls %d\n",
                outputs,damaged,3*pair_transform::fields);
}
"""


def host(reference: Path) -> None:
    """Exercise the emitted split bodies with real roots and integer boundary inputs."""
    source = (reference/"gfn_pair_transform.cuh").read_text()
    bodies = []
    calls = []
    settings = [dict(common=common, upper=upper, biased=biased)
                for common, upper in ((False, False), (True, False), (True, True))
                for biased in (False, True)]
    settings.extend([dict(funnel=True), dict(funnel=True, biased=True), dict(funnel=True, reverse=True)])
    settings.extend([dict(native=True, common=True), dict(native=True, funnel=True),
                     dict(native=True, funnel=True, reverse=True)])
    for options in settings:
        generated = install(source, **options)
        start = generated.index("PAIR_INLINE S fold(")
        end = generated.index("template<bool Last>", start)
        name = f"variant{len(bodies)}"
        bodies.append("namespace "+name+" {\n"+generated[start:end]+"\n}")
        calls.append(name+"::split")
    cpp = HOST.replace("VARIANTS", "#define PAIR_INLINE inline\n"+"\n".join(bodies))
    cpp = cpp.replace("CALLS", ",".join(calls))
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/"bias"
        run(["clang++", "-std=c++17", "-O1", "-fsanitize=undefined", "-fno-sanitize-recover=all",
             "-I", str(reference.resolve()), "-x", "c++", "-", "-o", str(binary)],
            input=cpp, cwd=tmp, text=True, check=True)
        run([str(binary)], check=True)


def listing(folder: Path) -> None:
    """Check both disassemblies and both multipliers before comparing instruction choices."""
    from gfn_skip_counts import instructions, opcode
    from gfn_skip_middle_scout_counts import paths as middle_paths
    from gfn_skip_signal_counts import MIDDLE, paths, pcs
    from gfn_skip_slope_counts import target

    kernels = instructions((folder/"assembly.txt").read_text(), False)
    assert kernels == instructions((folder/"second.txt").read_text(), True)
    middle, = [v for name, v in kernels.items() if "6middle" in name]
    _, route = middle_paths(middle)
    weighted, plain = len(route["S"]), len(route["T"])
    middle_visits = (6*weighted+5*plain)*4096
    rows = []
    for name, code in kernels.items():
        if "8pipeline" not in name:
            continue
        starts, _, _, _, total = paths(code, False, ordering_check=lambda _, __, loop: loop)
        back = pcs(code, "EXIT")[1]+1
        assert target(code[back]) == starts[1]
        forward = code[starts[1]:back+1]
        ops = Counter(map(opcode, forward))
        negates = sum(bool(re.fullmatch(r"IADD3 R\d+, -R\d+, RZ, RZ", s)) for s in forward)
        high = sum(bool(re.fullmatch(r"IMAD\.HI R.* R\d+", s)) for s in forward)
        rows.append((len(forward), negates, high, ops["IMAD.WIDE"], ops["LEA.HI"],
                     ops["SHF.L.W.U32.HI"], weighted, plain, total+middle_visits-MIDDLE))
    assert len(rows) == 2 and rows[0] == rows[1]
    print(folder.name, *rows[0])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the instruction checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("reference", type=Path, help="directory containing a generated packed build")
    cli.add_argument("--listings", nargs="+", type=Path, help="compare compiled builds instead of running Clang")
    args = cli.parse_args()
    if args.listings:
        print("Forward length, negations, register high, wide, LEA.HI, funnel, middle S, T, step")
        for folder in (args.reference, *args.listings):
            listing(folder)
    else:
        host(args.reference)
