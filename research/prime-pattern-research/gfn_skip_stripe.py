"""Pack each column lane's immutable roots into one aligned row of each plane."""

from argparse import ArgumentParser
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from gfn_five_sources import _replace


PACK = """
template<bool Inverse, int Base>
inline void fill_column(Bank* bank, int j, int start) {
    RootTwin* row = bank->stripe[int(Inverse)]+j+(Base == 32 ? 256 : 0);
    row[0] = {bank->first[0],layer_roots<Inverse,Base,0>(bank,start).group[0]};
    const auto a = layer_roots<Inverse,Base,1>(bank,start);
    const auto b = layer_roots<Inverse,Base,2>(bank,start);
    const auto c = layer_roots<Inverse,Base,3>(bank,start);
    row[32] = {a.group[0],a.group[1]};
    for (int i=0; i<2; ++i) row[32*(2+i)] = {b.group[2*i],b.group[2*i+1]};
    for (int i=0; i<4; ++i) row[32*(4+i)] = {c.group[2*i],c.group[2*i+1]};
}

inline void fill_stripes(Bank* bank) {
    for (int j=0; j<32; ++j) {
        fill_column<false,2>(bank,j,2+(j&1));
        fill_column<true,2>(bank,j,2+(j&1));
        fill_column<false,32>(bank,j,32+j);
        fill_column<true,32>(bank,j,32+j);
    }
}
"""


def fused_layers(source):
    """Keep the scout's four crossed register groups and replace only their roots."""
    start = source.index("PAIR_INLINE ColumnWords layer21(")
    calls = source[start:source.index("    return x;", start)].splitlines()
    calls = [line for line in calls if "cross_inverse<" in line]
    assert len(calls) == 4
    body = "".join(f"        const RootTwin root{i} = row[{32*i}];\n" for i in (2, 3, 1))
    body += "".join("    "+line+"\n" for line in calls)
    for i in range(4):
        body = body.replace(f"child.group[{i}]", f"root{2+i//2}.{'ab'[i%2]}")
    for i in range(2):
        body = body.replace(f"parent.group[{i}]", f"root1.{'ab'[i]}")
    assert ".group[" not in body
    return body


def striped_run(source, fused):
    """Reuse the exact register pairs and butterfly specialization of each layer."""
    body = """template<bool Inverse, int Base>
PAIR_INLINE ColumnWords stripe_run(ColumnWords x, const RootTwin* row) {
    static_assert(Base == 2 || Base == 32);
    const RootTwin header = row[0];
    const S q = header.a.value;
    const S nq = header.a.quotient;
"""
    for inverse in (True, False):
        body += "    if constexpr (Inverse) {\n" if inverse else "    } else {\n"
        depths = (3, 21, 0) if fused else (3, 2, 1, 0)
        for depth in (depths if inverse else range(4)):
            if depth == 21:
                body += fused_layers(source)
                continue
            start = source.index(f"PAIR_INLINE ColumnWords layer{depth}(")
            calls = source[start:source.index("    return x;", start)].splitlines()
            calls = [s for s in calls if "column_pair<" in s]
            assert len(calls) == 8
            first = (1 << depth)//2
            for i in range(first, 2*first):
                body += f"        const RootTwin root{i} = row[{32*i}];\n"
            for line in calls:
                group = int(line.split(">(")[0].rsplit(",", 1)[1])
                root = "header.b" if not depth else f"root{first+group//2}.{'ab'[group%2]}"
                line = line.replace("column_pair<", "stripe_pair<").replace(",q,w,start,", ",q,nq,")
                body += "    "+line.replace(f"roots.group[{group}]", root)+"\n"
    return body+"    }\n    return x;\n}\n\n"


def install(source: str, *, vector=False) -> str:
    """The vector lane permutation preserves bit four, hence first == 2+(second&1)."""
    source = _replace(source, "    Root first[single_capacity-104];",
                      """    static_assert(single_capacity-104-2048 >= head+2);
    Root first[single_capacity-104-2048];
    RootTwin stripe[2][16*32];""")
    source = _replace(source, "inline void make_roots(", "inline void fill_stripes(Bank*);\n\ninline void make_roots(")
    source = _replace(source, "    W product = 1;", "    fill_stripes(bank);\n    W product = 1;")
    source = _replace(source, "PAIR_INLINE LayerRoots<(1<<Depth)> layer_roots(",
                      """#if defined(__CUDACC__) || defined(__CUDA__)
__host__
#endif
PAIR_INLINE LayerRoots<(1<<Depth)> layer_roots(""")
    marker = "// For a run beginning at t = start-Base,"
    source = _replace(source, marker, PACK+"\n"+marker)
    start = source.index("template<bool Inverse, int Base, int Depth, int Group>")
    pair = source[start:source.index("    const S nq = ", start)]
    pair = pair.replace("column_pair(", "stripe_pair(").replace("const Bank* table, int start", "S nq")
    pair += """    static_assert(Base == 2 || Base == 32);
    if constexpr (Inverse) join<false>(a,b,w,q,nq,swap,direct,skip_inverse,biased);
    else split(a,b,w,q,nq,!direct && reverse,skip_forward);
}

"""
    fused = "x = layer21<Base>(x,q,w,start);" in source
    marker = ("template<bool Inverse, int Levels, int Base>\nPAIR_INLINE ColumnWords column_run("
              if fused else "PAIR_INLINE void front_pair(")
    source = _replace(source, marker, pair+striped_run(source, fused)+marker)
    start = source.index("template<bool Inverse, bool Held>\nPAIR_INLINE void ring_columns")
    end = source.index("__global__ void __launch_bounds__(256,3) middle", start)
    body = _replace(source[start:end], "    const S q = table->first[0].value;\n", "")
    body = _replace(body, "    ColumnWords x, y;",
                    "    const RootTwin* row = table->stripe[int(Inverse)]+(second-32);\n    ColumnWords x, y;")
    for inv in ("false", "true"):
        for base, var, index, offset in ((2, "y", "first", ""), (32, "x", "second", "+256")):
            body = _replace(body, f"column_run<{inv},4,{base}>({var},q,table,{index})",
                            f"stripe_run<{inv},{base}>({var},row{offset})")
    return source[:start]+body+source[end:]


CHECK = r"""
#include "gfn_pair_transform.cuh"
#include <cassert>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <random>

using namespace pair_transform;
using namespace pair_transform::detail;
static_assert(offsetof(Bank,stripe) == 262496);
static_assert(offsetof(Bank,wings) == 278880);
static_assert(offsetof(Bank,twins) == 279712);
static_assert(sizeof(ColumnWords) == 16*sizeof(S));

template<bool Inverse, int Base>
void check(const Bank& bank, int j, int start, ColumnWords words) {
    const RootTwin* row = bank.stripe[int(Inverse)]+(Base == 32 ? 256 : 0)+j;
    const auto ref = column_run<Inverse,4,Base>(words,bank.first[0].value,&bank,start);
    const auto out = stripe_run<Inverse,Base>(words,row);
    assert(std::memcmp(&ref,&out,sizeof(out)) == 0);
}

int main() {
    auto banks = pair_transform::roots();
    std::mt19937 rng(20261221);
    int total = 0;
    for (const auto& bank : banks) {
        for (int vector=0; vector<2; ++vector) {
            for (int lane=0; lane<512; ++lane) {
                const int first = 2+column_lane(lane)/256;
                const int permuted = (lane & ~40) | ((lane&8)<<2) | ((lane&32)>>2);
                const int j = (vector ? permuted : lane)/16;
                assert(first == 2+(j&1));
                S raw[16];
                for (auto& x : raw) x = S(rng()%2000001)-1000000;
                ColumnWords words;
                std::memcpy(&words,raw,sizeof(words));
                check<false,2>(bank,j,first,words);
                check<true,2>(bank,j,first,words);
                check<false,32>(bank,j,32+j,words);
                check<true,32>(bank,j,32+j,words);
                total += 64;
            }
        }
    }
    assert(total == 720896);
    std::printf("Matching signed column outputs %d\n",total);
}
"""


def original(j, inverse):
    """Byte addresses of the direct build's modulus, header and twin loads."""
    # Forward reads q once and -q twice. Inverse loads the pair and then -q.
    addresses = [0, 4] if inverse else [0, 4, 4]
    for base, i in ((2, j&1), (32, j)):
        prior = (base-2)//15
        start = 279712+16*7*prior
        addresses.append(8*(2+2*prior+inverse*base+i))
        addresses.append(start+16*(inverse*base+i))
        if base == 2 and inverse:
            addresses.extend(278880+16*(plane+i) for plane in (0, 2))
        else:
            addresses.extend(start+16*((2+inverse)*base+k) for k in (i, base-1-i))
        if base == 2:
            addresses.extend(278880+16*(4+8*inverse+plane+i) for plane in (0, 2, 4, 6))
        else:
            addresses.extend(start+16*(plane*base+k) for plane in (4+inverse, 6)
                             for k in (i, base-1-i))
    return addresses


def traffic():
    """Compare aligned sectors per load with the distinct footprint per field."""
    for vector in (False, True):
        old, new = set(), set()
        direct = packed = 0
        for warp in range(16):
            indices = set()
            for lane in range(32*warp, 32*warp+32):
                swapped = (lane & ~40) | ((lane&8)<<2) | ((lane&32)>>2)
                j = (swapped if vector else lane)//16
                assert j&1 == (lane>>4)&1
                indices.add(j)
            assert len(indices) == 2+2*vector
            assert len({j//2 for j in indices}) == 1+vector
            for inverse in (False, True):
                rows = [original(j, inverse) for j in indices]
                assert len(rows[0]) == 19-inverse
                for request in zip(*rows, strict=True):
                    sectors = {addr//32 for addr in request}
                    old.update(sectors)
                    direct += len(sectors)
            for plane in range(32):
                sectors = {(262496+16*(32*plane+j))//32 for j in indices}
                new.update(sectors)
                packed += len(sectors)
        assert (len(old), len(new)) == (143, 512)
        assert direct == 16*(37+16*vector) and packed == 16*32*(1+vector)
        print("Vector lanes", vector, "sectors direct, packed", direct*22*128, packed*22*128,
              "distinct per field", len(old), len(new))


def validate(folder, fused=False):
    source = (folder/"gfn_pair_transform.cuh").read_text()
    if fused:
        import gfn_skip_butterfly_scout as scout
        source = scout.inverse(scout.install(source))
    traffic()
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        (root/"gfn_pair_transform.cuh").write_text(install(source))
        code = root/"test.cpp"
        code.write_text(CHECK)
        exe = root/"check"
        subprocess.run(["clang++", "-std=c++20", "-O1", "-fsanitize=undefined",
                        "-fno-sanitize-recover=undefined", "-I", str(folder),
                        str(code), "-o", str(exe)], check=True)
        subprocess.run([str(exe)], check=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="direct constant source directory")
    parser.add_argument("--fused", action="store_true", help="enable both butterfly changes")
    args = parser.parse_args()
    validate(args.folder, args.fused)
