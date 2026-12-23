"""Audit the physical roots and virtual cost of variable-prime octet transforms."""

from collections import Counter
from math import prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_aligned_octet_supply import N, SHIFT, axes, fields, limits
from gfn_dither_columns_ptx import kernel_bodies
from gfn_dither_device import initializer
from gfn_five_sources import _replace
from gfn_warp_floor import EXTRA, RUNTIME, WARP, layout, octet, rounded


def panels():
    left, right = axes()
    xs = [x for x, _ in left]
    spans = [limits(xs, y) for y, _ in right]
    rows = [(i, j, y, group) for (i, j), (y, group) in zip(spans, right, strict=True)]
    lo = min((xs[i]*y, i, group) for i, _, y, group in rows)
    hi = max((xs[j-1]*y, j-1, group) for _, j, y, group in rows)
    weak = min((min(group), i, group) for i, _, _, group in rows)
    for _, i, group in (lo, hi, weak):
        yield left[i][1]+group+fields()[:6]


def dispatch_groups():
    left, right = axes()
    xs = [x for x, _ in left]
    always = {q for _, group in left for q in group} | set(fields()[:6])
    nearest = {q: ((1 << 32)+q//2)//q for q in always | {q for _, pair in right for q in pair}}
    assert all(nearest[q] == 4 for q in always)
    cases = Counter()
    for y, pair in right:
        first, last = limits(xs, y)
        cases[tuple(sorted(nearest[q] for q in pair))] += last-first
    assert sum(cases.values()) == 6_229_021
    print("Pair factors and clipped cells", sorted(cases.items()))
    for shifts in ((4,), (4, 8)):
        counts = Counter()
        for pair, n in cases.items():
            counts[sum(k not in shifts for k in pair)] += n
        print("Shifts, difficult field counts", shifts, sorted(counts.items()))


def arithmetic(group):
    source = rounded.arithmetic()
    start = source.index("constexpr U primes[] = ")
    end = source.index("static_assert(", start)
    assert len(group) == 11 and all(7*q < 1 << 33 for q in group)
    return source[:start]+"constexpr U primes[] = "+initializer(group)+";\n"+source[end:]


BANK = """
    for (int i=0; i<deep; ++i) {
        bank->tail[i] = out[deep+i].quotient;
        bank->tail[deep+i] = oriented::encode(powers[deep+i],q).quotient;
        const U inverse = q-powers[2*deep-1-i];
        bank->back[i] = oriented::encode(inverse,q).quotient;
    }
"""


def shorter(source):
    """Generate only the 18 active levels. Keep the existing first and inverse grids."""
    source = _replace(source, "length = size/2;", "length = size/8;")
    source = _replace(source, "pitch = length+short_inverse+3*deep;", "pitch = length+short_inverse;")
    source = _replace(source, "tail[7*deep]", "tail[2*deep]")
    source = _replace(source, "back[3*deep]", "back[deep]")
    source = _replace(source, "sizeof(Bank)==6501248", "sizeof(Bank)==2831232")
    source = _replace(source, "root_of_order(size,q)", "root_of_order(2*length,q)")
    source = _replace(source, "out[0] = {S(q),0};", "out[0] = {S(q),S(((W(1)<<32)+q/2)/q)};")
    source = _replace(source, "out[reverse] = oriented::encode", "if (base<deep) out[reverse] = oriented::encode")
    start = source.index("    for (int i=0; i<10*deep; ++i)")
    end = source.index("\n}", start)
    return _replace(source[:start]+BANK+source[end:], "start+3*deep,q", "start+deep,q")


def variable_floor(*, hoist=True):
    source = shorter(layout(forward=True, inverse=True))
    source = _replace(source, "S fold(S a, S q)", "S fold(S a, S q, S k)")
    source = _replace(source, "U(a>>30)", "U(oriented::high(a,k))")
    assert source.count("bool cheap)") == 2
    source = source.replace("bool cheap)", "bool cheap, S k)")
    for argument in ("input", "sum"):
        source = _replace(source, f"fold({argument},q)", f"fold({argument},q,k)")
    source = _replace(source, "fold(a+b,q)", "fold(a+b,q,table->first[0].quotient)")
    for arg in ("depth&1", "Levels==4 && !(depth&1)", "Depth&1", "!(Depth&1)"):
        source = _replace(source, ","+arg+");", ","+arg+",table->first[0].quotient);")
    if not hoist:
        return source
    source = source.replace("table->first[0].quotient", "scale")
    source = source.replace("S q, const Bank*", "S q, S scale, const Bank*")
    source = source.replace(",q,w,start)", ",q,scale,w,start)")
    source = source.replace(",q,table,", ",q,scale,table,")
    return source.replace("const S q = table->first[0].value;",
                          "const S q = table->first[0].value, scale = table->first[0].quotient;")


def subset(source):
    """Offset a contiguous batch at launch. Fields interact only in the carry."""
    source = _replace(source, "inline void square(const U* input, U* work, const Bank* table) {",
                      """inline void square(const U* input, U* work, const Bank* table, int start, int count) {
    input += start*size;
    work += start*size;
    table += start;""")
    assert source.count(",fields),") == 3
    return source.replace(",fields),", ",count),")


def counts(folder, source):
    (folder/rounded.LAYOUT).write_text(source)
    records = {}
    for name, _, ops in kernel_bodies(folder, "#include <gfn_pair_transform.cuh>\n"):
        label = "middle" if "middle" in name else ("inverse" if "ILb1E" in name else "forward")
        assert label not in records
        records[label] = ops
    assert len(records) == 3
    return records


def compare(folder, group):
    (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA)
    (folder/rounded.ARITHMETIC).write_text(arithmetic(group))
    for label, original, revised, expected in (
            ("octet", octet.layout(), shorter(octet.layout()), 8_838_021_632),
            ("alternating", layout(forward=True, inverse=True), variable_floor(), 8_033_501_696)):
        old, new = counts(folder, original), counts(folder, revised)
        totals = []
        for panel in (old, new):
            per_lane = [sum(panel[k].values()) for k in ("forward", "middle", "inverse")]
            transform = sum(per_lane)*11*(N//16)
            totals.append(transform+770*8257*256)
            print(label, "counts, transform, whole", per_lane, transform, totals[-1])
        assert totals[0] == expected
        print("Percentage change", 100*(totals[1]/totals[0]-1))
        for key in old:
            print(key, "new", dict(new[key]-old[key]), "removed", dict(old[key]-new[key]))
            for op in old[key].keys() | new[key].keys():
                if op.startswith(("st.", "bar.", "shfl.", "ld.shared.")):
                    assert old[key][op] == new[key][op]
        if label == "octet":
            assert old == new
    assert totals[1]*1000 <= totals[0]*1001
    for key, swaps in (("forward", 32), ("middle", 80), ("inverse", 32)):
        assert new[key]-old[key] == {"mul.hi.s32": swaps, "ld.global.v2.b32": 1}
        assert old[key]-new[key] == {"shr.s32": swaps, "ld.global.b32": 1}
    shifted = shorter(layout(forward=True, inverse=True))
    for k, source, reference in ((4, shifted, old),
                                 (8, _replace(shifted, "U(a>>30)", "U(a>>29)"), old),
                                 (0, variable_floor(), new)):
        assert counts(folder, subset(source)) == reference
        print("Matching subset instruction histogram, k (0 for generic)", k)


HOST_CHECK = r"""
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <random>
#include <vector>
#include "gfn_pair_transform.cuh"

using namespace pair_transform;
using oriented::I;
using dither_ntt::detail::power;
constexpr W R = W(1)<<32;
using Lane = std::array<S,16>;

U residue(I v, U q) {
    return U((v%q+q)%q);
}

bool correct(Root entry, U expected, U q) {
    const I error = I(entry.quotient)*q-I(entry.value)*I(R);
    return residue(entry.value,q) == expected && 2*std::abs(error)<q;
}

// Walk powers in exponent order. The independently generated values are
// stored by the 18-bit reversal of that exponent.
std::vector<U> natural_roots(U q) {
    U a = 2;
    while (power(a,(q-1)/2,q) != q-1) ++a;
    const U root = power(a,(q-1)/(2*length),q);
    assert(power(root,length,q) == q-1);
    U w = 1;
    std::vector<U> values(length);
    for (int i=0; i<length; ++i) {
        int index = 0;
        for (int j=0; j<18; ++j) index = 2*index+((i>>j)&1);
        values[index] = w;
        w = U(W(w)*root%q);
    }
    assert(w == q-1);
    return values;
}

template<int Base, int Levels>
void audit(const Bank* table, U q, const std::vector<U>& natural, int& checked) {
    for (int width=1; width<(1<<Levels); width*=2) {
        const int span = width*Base;
        for (int j=0; j<span; ++j) {
            const int start = Base+j/width;
            const int group = j%width;
            const int slot = start+(width-1+group)*Base;
            const int mirror = (2*width+1-group)*Base-1-start;
            const U w = natural[span+j];
            const U inverse = q-natural[2*span-1-j];
            assert(W(w)*inverse%q == 1);
            if constexpr (Base==deep) {
                assert(correct(detail::load<deep>(table,slot,q), (j&2) ? inverse : w, q));
                assert(correct(detail::load<deep>(table,slot+deep,q), w, q));
                assert(correct(detail::load<deep,true>(table,slot,q), inverse, q));
                checked += 3;
            } else if (Base>1 && width<=2) {
                assert(correct(detail::load<Base>(table,slot,q), (j&2) ? inverse : w, q));
                assert(correct(detail::load<Base,true>(table,slot,q), (j&1) ? w : inverse, q));
                checked += 2;
            } else {
                const bool reverse = group&2, swap = group&1;
                const Root f = detail::load<Base>(table,reverse ? mirror : slot,q);
                const Root b = detail::load<Base>(table,swap ? slot : mirror,q);
                assert(correct(f, reverse ? q-inverse : w, q));
                assert(correct(b, swap ? w : q-inverse, q));
                checked += 2;
            }
        }
    }
}

Lane terminal(const Bank* bank, S q, int slot, const Lane& input) {
    Lane x = input;
    if (slot&2) std::swap_ranges(x.begin(),x.begin()+8,x.begin()+8);
    const S scale = bank->first[0].quotient;
    detail::run<false,1,deep>(x.data(),q,scale,bank,slot);
    for (S v : x) assert(2*std::abs(I(v)) < 3*I(q));
    detail::terminal(x.data(),q,scale,bank,slot);
    return x;
}

bool verify(const Lane& output, const Lane& input, U q, U w, bool reverse) {
    const U square = W(w)*w%q;
    const U correction = reverse ? square : 1;
    std::array<U,16> expected{};
    for (int i=0; i<16; ++i) {
        for (int j=0; j<16; ++j) {
            const int k = (i+j)&15;
            const U product = residue(I(input[i])*input[j],q);
            expected[k] = (expected[k]+W(product)*(i+j>=16 ? square : 1))%q;
        }
    }
    for (int i=0; i<16; ++i) {
        const U scaled = W(residue(output[i],q))*R%q;
        if (W(scaled)*correction%q != 2*W(expected[i])%q) return false;
    }
    return true;
}

int main() {
    std::mt19937 rng(2026122192);
    std::vector<Bank> banks(1);
    Bank* bank = banks.data();
    int checked = 0, trials = 0, damaged = 0;
    for (U q : std::vector<U>ACTIVE_FIELDS) {
        detail::make_roots(bank,q);
        const auto natural = natural_roots(q);
        assert(bank->first[0].value == S(q));
        const int k = bank->first[0].quotient;
        assert(2*std::abs(I(k)*q-I(R)) < q);
        audit<1,1>(bank,q,natural,checked);
        audit<2,4>(bank,q,natural,checked);
        audit<32,4>(bank,q,natural,checked);
        audit<512,4>(bank,q,natural,checked);
        audit<8192,4>(bank,q,natural,checked);
        audit<deep,1>(bank,q,natural,checked);
        const S extent = S((7*I(q)-1)/4);
        for (int index=0; index<32; ++index) {
            const int suffix = index<4 ? index : index<8 ? deep-8+index : rng()%deep;
            const int slot = deep+suffix;
            Lane input;
            for (S& x : input) {
                x = S(I(rng()%(2*I(extent)+1))-extent);
                if (index<8) x = (rng()&1) ? extent : -extent;
            }
            const auto y = terminal(bank,q,slot,input);
            assert(verify(y,input,q,natural[slot],slot&2));
            for (S z : y) assert(-I(q)<4*I(z) && 4*I(z)<5*I(q));
            ++trials;
            if (index>=8) {
                for (S* entry : {bank->tail+slot,bank->back+suffix}) {
                    const S saved = *entry;
                    *entry = 0;
                    const auto bad = terminal(bank,q,slot,input);
                    assert(!verify(bad,input,q,natural[slot],slot&2));
                    *entry = saved;
                    ++damaged;
                }
            }
        }
    }
    std::cout << "Root fetches, terminals, detected defects "
              << checked << " " << trials << " " << damaged << std::endl;
}
"""


def host_check(folder, groups):
    active = sorted(set().union(*groups))
    host = folder/"check.cpp"
    host.write_text(_replace(HOST_CHECK, "ACTIVE_FIELDS", initializer(active)))
    (folder/rounded.LAYOUT).write_text(variable_floor())
    run(["clang++", "-std=c++17", "-Wall", "-Wextra", "-Werror", "-O2",
         "-fno-sanitize-recover=all", "-fsanitize=undefined", "-I", folder,
         "-I", rounded.ROOT, host, "-o", folder/"check"], timeout=20, check=True)
    run([folder/"check"], timeout=20, check=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable exact checks")
    with TemporaryDirectory() as name:
        dispatch_groups()
        candidates = list(panels())
        for group in candidates:
            print("Radix and fields", SHIFT*prod(group[:5]), group)
        compare(Path(name), candidates[0])
        host_check(Path(name), candidates)
