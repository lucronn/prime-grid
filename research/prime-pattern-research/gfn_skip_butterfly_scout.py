"""Fold adjacent butterfly sums into the existing low-word products."""

from argparse import ArgumentParser
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_five_sources import _replace


def install(source: str) -> str:
    """Keep the corrected floor products and every signed representative."""
    return _replace(source, """    const S x = skip ? input : fold(input,nq);
    const S y = skip ? oriented::times(other,root,q) : floor_times(other,root,q);
    const S sum = skip ? x+y : (x-q)+y;""", """    if (skip) {
        const S h = oriented::rounded_high(other,root.quotient);
        const U partial = U(input)+U(other)*U(root.value);
        // Fold the sign into the product addend. Keep the original rounding.
        const U sum = reverse ? U(h)*U(q)-partial : partial+U(h)*U(nq);
        const U delta = U(input)+U(input)+(reverse ? sum : 0u-sum);
        a = S(reverse ? delta : sum);
        b = S(reverse ? sum : delta);
        return;
    }
    const S x = fold(input,nq);
    const S y = floor_times(other,root,q);
    const S sum = (x-q)+y;""")


INVERSE = """PAIR_INLINE U add_weighted(U plain, S delta, Root root, S nq) {
    const S h = oriented::rounded_high(delta,root.quotient);
    const U partial = plain+U(delta)*U(root.value);
    return partial+U(h)*U(nq);
}

template<bool Swap>
PAIR_INLINE void cross_inverse(S& a, S& b, S& c, S& d, S q, S nq,
                               Root even, Root odd, Root parent) {
    // Layer two sends (P0,W0) and (W1,P1) to the two layer-one joins.
    const U p0 = U(a)+U(b)-U(q);
    const U p1 = U(c)+U(d)-U(q);
    const U sum0 = add_weighted(p0,S(U(c)-U(d)),odd,nq);
    const U sum1 = add_weighted(p1,S(U(b)-U(a)),even,nq);
    const S delta0 = S(p0+p0-sum0);
    const S delta1 = S(sum1-p1-p1);
    const S plain0 = fold(S(sum0),nq);
    const S plain1 = fold(S(sum1),nq);
    const S weighted0 = floor_times(delta0,parent,q);
    const S weighted1 = floor_times(delta1,parent,q);
    a = Swap ? weighted0 : plain0;
    b = Swap ? weighted1 : plain1;
    c = Swap ? plain0 : weighted0;
    d = Swap ? plain1 : weighted1;
}

template<int Base>
PAIR_INLINE ColumnWords layer21(ColumnWords x, S q, const Bank* w, int start) {
    const S nq = w->first[0].quotient;
    const auto child = layer_roots<true,Base,2>(w,start);
    const auto parent = layer_roots<true,Base,1>(w,start);
    cross_inverse<false>(x.r0,x.r2,x.r4,x.r6,q,nq,child.group[0],child.group[1],parent.group[0]);
    cross_inverse<false>(x.r1,x.r3,x.r5,x.r7,q,nq,child.group[0],child.group[1],parent.group[0]);
    cross_inverse<true>(x.r8,x.r10,x.r12,x.r14,q,nq,child.group[2],child.group[3],parent.group[1]);
    cross_inverse<true>(x.r9,x.r11,x.r13,x.r15,q,nq,child.group[2],child.group[3],parent.group[1]);
    return x;
}

"""


def inverse(source: str) -> str:
    """Join local inverse depths two and one without materializing either weighted child."""
    marker = "template<bool Inverse, int Levels, int Base>\nPAIR_INLINE ColumnWords column_run("
    source = _replace(source, marker, INVERSE+marker)
    return _replace(source, """        x = layer2<Inverse,Base>(x,q,w,start);
        x = layer1<Inverse,Base>(x,q,w,start);""", """        x = layer21<Base>(x,q,w,start);""")


HOST = r"""
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <gfn_pair_transform.cuh>
#include "updated.cuh"

using namespace oriented;
static pair_transform::Bank baseline;
static updated::Bank candidate;
static U state = 131072;
static int words = 0;

template<bool Back, int Base>
void check(S q, int start) {
    constexpr int levels = Base==1 ? 1 : 4;
    constexpr S limit = Back ? (1<<30)-1 : 2141433635;
    const S high = Base==1 ? q : (Back && Base==8192 ? q+q/4 : limit);
    const S low = Back && Base==8192 ? -q/4 : -high;
    const S edges[] = {low,high,high,low,-1,0,low+1,high-1};
    for (int trial=0; trial<2; ++trial) {
        S x[16];
        for (int i=0; i<16; ++i) {
            state = state*1664525u+1013904223u;
            const S random = S(I(low)+state%U(I(high)-low+1));
            x[i] = trial==0 ? edges[(i+start)&7] : random;
        }
        pair_transform::detail::ColumnWords ref;
        updated::detail::ColumnWords test;
        static_assert(sizeof(ref)==sizeof(x) && sizeof(test)==sizeof(x));
        std::memcpy(&ref,x,sizeof(x));
        std::memcpy(&test,x,sizeof(x));
        ref = pair_transform::detail::column_run<Back,levels,Base>(ref,q,&baseline,start);
        test = updated::detail::column_run<Back,levels,Base>(test,q,&candidate,start);
        if (std::memcmp(&ref,&test,sizeof(x))) {
            std::fprintf(stderr,"Mismatch q=%d inverse=%d base=%d start=%d trial=%d\n",
                         q,int(Back),Base,start,trial);
            std::exit(1);
        }
        words += 16;
    }
}

template<int Base>
void sweep(S q) {
    for (int i=Base; i<2*Base; ++i) {
        check<false,Base>(q,i);
        check<true,Base>(q,i);
    }
}

int main() {
    static_assert(sizeof(baseline)==sizeof(candidate));
    for (S q : primes) {
        pair_transform::detail::make_roots(&baseline,q);
        std::memcpy(&candidate,&baseline,sizeof(baseline));
        for (int i=1; i<=16; ++i) check<false,1>(q,i);
        sweep<2>(q);
        sweep<32>(q);
        sweep<512>(q);
        sweep<8192>(q);
        // An encoded unit exposes the half-tie error if we move the minus
        // sign from after a rounded multiplication to before it.
        const Root unit = encode(1,q);
        const S y = 1<<29;
        S a = y, b = 0;
        updated::detail::split(a,b,unit,q,-q,true,true);
        if (a!=q-y || b!=q-y || times(-y,unit,q)==b) return 2;
    }
    std::printf("Bit-identical column outputs %d, half-tie controls %d\n",
                words,pair_transform::fields);
}
"""


def host(reference: Path) -> None:
    """Compile and run the original and both replacements side by side."""
    reference = reference.resolve()
    source = (reference/"gfn_pair_transform.cuh").read_text()
    updated = _replace(inverse(install(source)), "namespace pair_transform {", "namespace updated {")
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/"butterflies"
        (Path(tmp)/"updated.cuh").write_text(updated)
        run(["clang++", "-std=c++17", "-O1", "-fsanitize=undefined", "-fno-sanitize-recover=all",
             "-I", str(reference), "-x", "c++", "-", "-o", str(binary)],
            cwd=tmp, input=HOST, text=True, check=True)
        run([str(binary)], check=True)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("reference", type=Path, help="directory containing a generated direct build")
    host(cli.parse_args().reference)
