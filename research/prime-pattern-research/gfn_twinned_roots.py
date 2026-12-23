"""Pair mirrored roots in the fixed-index GFN octet without changing its arithmetic."""

from argparse import ArgumentParser
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_five_sources import _replace


BANK = """// Each run for B has two single-root and seven double-root planes.
// Keep q, the base-one root, and the deep tables at their old byte offsets.
constexpr int root_rows = 2+32+512+8192;
struct alignas(16) RootTwin {
    Root a, b;
};
static_assert(sizeof(RootTwin)==16 && sizeof(Root)==8);
constexpr int single_capacity = deep+short_inverse-14*root_rows;
static_assert(single_capacity>=2+2*root_rows && single_capacity%4==0);
struct Bank {
    Root first[single_capacity];
    RootTwin twins[7*root_rows];"""


BUILD = """    bank->first[0] = out[0];
    bank->first[1] = out[1];
    for (int b=2; b<deep; b*=16) {
        const int prior = (b-2)/15;
        for (int i=0; i<b; ++i) {
            const Root* f = out.data()+b+i;
            const Root* r = out.data()+inverse_start(b)+i;
            bank->first[2+2*prior+i] = f[0];
            bank->first[2+2*prior+b+i] = r[0];
            RootTwin* twin = bank->twins+7*prior+i;
            twin[0] = {f[b], f[2*b]};
            twin[b] = {r[b], r[2*b]};
            // Depth two uses groups (0,1) or (3,1), duplicating group 1.
            twin[2*b] = {f[3*b], f[4*b]};
            twin[3*b] = {f[6*b], f[4*b]};
            // Depth three uses (0,4) or (3,7) and always (1,5).
            twin[4*b] = {f[7*b], f[11*b]};
            twin[5*b] = {f[10*b], f[14*b]};
            twin[6*b] = {f[8*b], f[12*b]};
        }
    }"""


LOAD = """    static_assert(Base==deep);
    const S t = Back ? table->back[index-deep] : table->tail[index-deep];
    return {oriented::rounded_high(t,q),t};
}

template<int Count>
struct LayerRoots {
    Root group[Count];
};

template<bool Inverse, int Base, int Depth>
PAIR_INLINE LayerRoots<(1<<Depth)> layer_roots(const Bank* table, int start) {
    static_assert(Base==1 || Base==2 || Base==32 || Base==512 || Base==8192);
    if constexpr (Base==1) {
        static_assert(Depth==0);
        return {{table->first[1]}};
    } else {
        constexpr int prior = (Base-2)/15;
        const int i = start-Base;
        if constexpr (Depth==0) {
            constexpr int plane = 2+2*prior+(Inverse ? Base : 0);
            return {{table->first[plane+i]}};
        } else {
            constexpr int plane = 7*prior+(2*(Depth-1)+int(Inverse))*Base;
            const RootTwin normal = table->twins[plane+i];
            if constexpr (Depth==1) {
                return {{normal.a, normal.b}};
            } else {
                const int j = Base-1-i;
                const RootTwin mirror = table->twins[plane+j];
                if constexpr (Depth==2) {
                    if constexpr (Inverse) return {{mirror.a, normal.b, mirror.b, normal.a}};
                    return {{normal.a, normal.b, mirror.b, mirror.a}};
                } else {
                    static_assert(Depth==3);
                    constexpr int common = 7*prior+6*Base;
                    const RootTwin shared = table->twins[common+i];
                    const RootTwin reflected = table->twins[common+j];
                    if constexpr (Inverse) {
                        return {{mirror.b, shared.a, reflected.b, normal.a,
                                 mirror.a, shared.b, reflected.a, normal.b}};
                    }
                    return {{normal.a, shared.a, reflected.b, mirror.b,
                             normal.b, shared.b, reflected.a, mirror.a}};
                }
            }
        }
    }
}"""


def layout(source):
    """Retarget only the fixed octet's root storage and fetches."""
    source = _replace(source, """struct Bank {
    Root first[deep];
    Root inverse[short_inverse];""", BANK)
    source = _replace(source, """    for (int i=0; i<deep; ++i) bank->first[i] = out[i];
    for (int i=0; i<short_inverse; ++i) bank->inverse[i] = out[length+i];""", BUILD)
    begin = source.index("    if constexpr (Base==deep) {", source.index("PAIR_INLINE Root load("))
    end = source.index("\n}", begin)+2
    source = source[:begin]+LOAD+source[end:]
    source = _replace(source, """void column_pair(S& a, S& b, S q, const Bank* table, int start) {
    constexpr int width = 1<<Depth;""", "void column_pair(S& a, S& b, S q, Root w) {")
    begin = source.index("    constexpr bool mirrored =", source.index("void column_pair("))
    end = source.index("    if constexpr (Inverse) join", begin)
    source = source[:begin]+source[end:]
    for depth in range(4):
        signature = f"ColumnWords layer{depth}(ColumnWords x, S q, const Bank* w, int start) {{"
        fetch = f"    const auto roots = layer_roots<Inverse,Base,{depth}>(w,start);"
        source = _replace(source, signature, signature+"\n"+fetch)
        half = 8 >> depth
        for k in range(8):
            group, offset = divmod(k, half)
            first = 2*half*group+offset
            prefix = f"column_pair<Inverse,Base,{depth},{group}>(x.r{first},x.r{first+half},q,"
            source = _replace(source, prefix+"w,start);", prefix+f"roots.group[{group}]);")
    return source


AUDIT = r"""
#include <cstddef>
static_assert(offsetof(Bank, tail)==8*(deep+short_inverse));
static_assert(offsetof(Bank, back)==offsetof(Bank, tail)+4*7*deep);
static_assert(offsetof(Bank, twins)%32==0 && sizeof(Bank)%32==0);

// Tag every record by its offset in units of eight bytes. A warp uses one
// index at Base 512, and two consecutive indices starting at an even index
// for Bases 2, 32 and 8192. All accesses to each pair must fit one sector.
template<int Base, int Depth, bool Inverse>
int geometry(const Bank* tags, std::vector<bool>& seen) {
    constexpr int width = 1<<Depth;
    constexpr int lanes = Base==512 ? 1 : 2;
    int requests = 0;
    for (int i=0; i<Base; i+=lanes) {
        const auto first = detail::layer_roots<Inverse,Base,Depth>(tags,Base+i);
        const auto last = detail::layer_roots<Inverse,Base,Depth>(tags,Base+i+lanes-1);
        std::array<int,width> offsets;
        for (int g=0; g<width; ++g) {
            const int x = first.group[g].value;
            const int y = last.group[g].value;
            assert(x/4==y/4 && std::abs(x-y)==(lanes-1)*(Depth ? 2 : 1));
            assert((x>=single_capacity)==(Depth>0));
            seen.at(x) = true;
            seen.at(y) = true;
            offsets[g] = x;
        }
        std::sort(offsets.begin(), offsets.end());
        assert(std::adjacent_find(offsets.begin(), offsets.end())==offsets.end());
        if constexpr (Depth>0) {
            for (int g=0; g<width; g+=2)
                assert(offsets[g]%2==0 && offsets[g+1]==offsets[g]+1);
        }
        requests += Depth ? width/2 : 1;
    }
    return requests;
}

template<int Base, int Depth, bool Inverse>
int errors(const Bank* bank, U q, const std::vector<U>& powers) {
    constexpr int width = 1<<Depth;
    constexpr int span = Base*width;
    int wrong = 0;
    for (int i=0; i<Base; ++i) {
        const auto fetched = detail::layer_roots<Inverse,Base,Depth>(bank,Base+i);
        for (int g=0; g<width; ++g) {
            const int k = i*width+g;
            const U w = powers[span+k];
            const U reciprocal = q-powers[2*span-1-k];
            assert(W(w)*reciprocal%q==1);
            U expected;
            if constexpr (Base>1 && Depth<2) {
                expected = (Inverse ? !(k&1) : (k&2)) ? reciprocal : w;
            } else {
                // A reflected natural slot stores -1/w. The join reverses
                // its difference to supply the other minus sign.
                expected = (Inverse ? !(g&1) : (g&2)) ? q-reciprocal : w;
            }
            const Root got = fetched.group[g];
            if (2*std::abs(I(got.value))>=q || !correct(got,expected,q)) ++wrong;
        }
    }
    return wrong;
}

template<int Base, int Depth=0>
void audit(const Bank* bank, const Bank* tags, U q, const std::vector<U>& powers,
           std::vector<bool>& seen, int& requests, int& tested) {
    assert((errors<Base,Depth,false>(bank,q,powers)==0));
    assert((errors<Base,Depth,true>(bank,q,powers)==0));
    tested += 2*Base*(1<<Depth);
    if constexpr (Base>1) {
        if (q==primes[0]) {
            requests += geometry<Base,Depth,false>(tags,seen);
            requests += geometry<Base,Depth,true>(tags,seen);
        }
        if constexpr (Depth<3)
            audit<Base,Depth+1>(bank,tags,q,powers,seen,requests,tested);
    }
}

int main() {
    std::vector<Bank> storage(2);
    Bank* bank = storage.data();
    Bank* tags = bank+1;
    for (int i=0; i<single_capacity; ++i) tags->first[i].value = i;
    for (int i=0; i<7*root_rows; ++i) {
        tags->twins[i].a.value = single_capacity+2*i;
        tags->twins[i].b.value = single_capacity+2*i+1;
    }
    std::vector<bool> seen(deep+short_inverse);
    int requests = 0, tested = 0, controls = 0;
    for (U q : primes) {
        detail::make_roots(bank,q);
        assert(bank->first[0].value==S(q));
        const auto powers = natural_roots(q);
        audit<1>(bank,tags,q,powers,seen,requests,tested);
        audit<2>(bank,tags,q,powers,seen,requests,tested);
        audit<32>(bank,tags,q,powers,seen,requests,tested);
        audit<512>(bank,tags,q,powers,seen,requests,tested);
        audit<8192>(bank,tags,q,powers,seen,requests,tested);
        // Inverse singleton, duplicated second-depth field, shared third-depth field.
        Root& inverse = bank->first[4];
        inverse = {-inverse.value,-inverse.quotient};
        assert((errors<2,0,true>(bank,q,powers)==1));
        inverse = {-inverse.value,-inverse.quotient};
        RootTwin& duplicate = bank->twins[3*2];
        std::swap(duplicate.a,duplicate.b);
        assert((errors<2,2,true>(bank,q,powers)==4));
        assert((errors<2,2,false>(bank,q,powers)==0));
        std::swap(duplicate.a,duplicate.b);
        Root& shared = bank->twins[7*root_rows-1].a;
        shared.quotient ^= 1;
        assert((errors<8192,3,false>(bank,q,powers)==2));
        assert((errors<8192,3,true>(bank,q,powers)==2));
        shared.quotient ^= 1;
        controls += 3;
    }
    assert(tested==fields*(2+30*root_rows));
    assert(std::count(seen.begin(),seen.end(),true)==16*root_rows);
    assert(requests==16*(512+(2+32+8192)/2));
    std::cout << "Signed root checks, used early records excluding q and Base 1, "
              << "single-sector requests over distinct warp starts, controls "
              << tested << " " << 16*root_rows << " " << requests << " " << controls << '\n';
}
"""


def check():
    """Compile the actual accessor with the independent natural-order root oracle."""
    from gfn_aligned_octet_transform import HOST_CHECK
    from gfn_direct_sass import generate
    from gfn_direct_sixteen import rounded

    prefix = HOST_CHECK[:HOST_CHECK.index("template<int Base, int Levels>")]
    # The independent oracle normally targets a shorter bank with 18 levels.
    prefix = _replace(prefix, "j<18", "(1<<j)<length").replace("18-bit", "20-bit")
    with TemporaryDirectory() as name:
        folder = Path(name)
        (folder/rounded.ARITHMETIC).write_text(rounded.arithmetic())
        (folder/rounded.LAYOUT).write_text(layout(generate()["fixed_row8"]))
        program = folder/"audit"
        compiler = ["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
                    "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder,
                    "-I", rounded.ROOT, "-x", "c++", "-", "-o", program]
        run(compiler, cwd=folder, input=prefix+AUDIT, text=True, check=True, timeout=30)
        run([program], check=True, timeout=30)


if __name__ == "__main__":
    ArgumentParser(description=__doc__, allow_abbrev=False).parse_args()
    check()
