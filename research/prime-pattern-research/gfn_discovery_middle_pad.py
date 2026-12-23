"""Stage one inverse root row in eight unused transpose pads of the middle."""

from gfn_five_sources import _replace


PACK = """
// A block has one B=512 start shared by all eight warps. Preserve the
// existing bank offsets. Only the previously vacant single-root slots change.
constexpr int packet_start = (unit_slot+16) & ~15;
static_assert(packet_start > unit_slot && packet_start+512*16 <= single_capacity);
static_assert(packet_start%16 == 0 && sizeof(Bank)%128 == 0);
inline void pack_inverse(Bank* bank);
"""

BUILD = """
template<int Depth>
inline void pack_depth(const Bank* bank, int row, Root* output) {
    const auto values = layer_roots<true,512,Depth>(bank,row);
    for (int j=0; j<(1<<Depth); ++j) output[(1<<Depth)+j] = values.group[j];
}

inline void pack_inverse(Bank* bank) {
    for (int row=512; row<1024; ++row) {
        Root* output = bank->first+packet_start+(row-512)*16;
        output[0] = bank->first[0];
        pack_depth<0>(bank,row,output);
        pack_depth<1>(bank,row,output);
        pack_depth<2>(bank,row,output);
        pack_depth<3>(bank,row,output);
    }
}

// The transpose uses vectors 0..15 in each group of 17. The first
// eight pads occupy different four-bank groups. The first block-wide
// reorder barrier publishes these writes before the last inverse run.
PAIR_INLINE int inverse_pad(int pair) {
    return 17*pair+16;
}

PAIR_INLINE void stage_inverse(TileWord* scratch, const Bank* table, int row, int lane) {
    if (lane<8) {
        const Root* src = table->first+packet_start+(row-512)*16+2*lane;
        TileWord word;
#if defined(__CUDA_ARCH__)
        asm("ld.global.v4.s32 {%0,%1,%2,%3}, [%4];"
            : "=r"(word.v[0]), "=r"(word.v[1]), "=r"(word.v[2]), "=r"(word.v[3])
            : "l"(src));
#else
        __builtin_memcpy(&word,src,sizeof(word));
#endif
        scratch[inverse_pad(lane)] = word;
    }
}

PAIR_INLINE S negative_modulus(const Bank* table) {
    return table->first[0].quotient;
}

PAIR_INLINE S negative_modulus(const TileWord* scratch) {
    return scratch[inverse_pad(0)].v[1];
}

template<bool Inverse, int Base, int Depth>
PAIR_INLINE LayerRoots<(1<<Depth)> layer_roots(const TileWord* scratch, int) {
    static_assert(Inverse && Base==512 && 0<=Depth && Depth<4);
    constexpr int count = 1<<Depth;
    LayerRoots<count> values;
    #pragma unroll
    for (int j=0; j<count; ++j) {
        const int k = count+j;
        const TileWord pair = scratch[inverse_pad(k/2)];
        values.group[j] = {pair.v[2*(k&1)],pair.v[2*(k&1)+1]};
    }
    return values;
}

"""


def layout(header: str) -> str:
    """Use the existing inverse arithmetic with a second, padded root source."""
    tile_start = header.index("struct alignas(16) TileWord {")
    tile_stop = header.index("// At stride 256", tile_start)
    tile = header[tile_start:tile_stop]
    header = _replace(header, tile, "")
    header = _replace(header, "inline void make_roots(Bank* bank, U q) {",
                      PACK+"\ninline void make_roots(Bank* bank, U q) {")
    stop = header.index("\n}\n", header.index("inline void make_roots("))
    header = header[:stop].rstrip()+"\n    pack_inverse(bank);"+header[stop:]
    # Use the actual twinned reader at setup so orientation and mirror
    # choices cannot drift from the original global path.
    proto = "PAIR_INLINE LayerRoots<(1<<Depth)> layer_roots(const Bank* table, int start)"
    header = _replace(header, proto, "#if defined(__CUDACC__) || defined(__CUDA__)\n"
                      "__host__\n#endif\n"+proto)
    header = _replace(header, "// For a run beginning", tile+BUILD+"// For a run beginning")

    # The final inverse instantiates these routines on TileWord. All other
    # calls still deduce Bank, including the exterior and cooperative columns.
    inverse = "reflected_inverse" if "ColumnWords reflected_inverse(" in header else "layer21"
    for name in ("column_pair", "layer0", "layer3", inverse, "column_run", "run"):
        start = header.index(" "+name+"(")
        template = header.rindex("template<", 0, start)
        end = header.index("\n}", start)
        body = header[template:end]
        body = _replace(body, ">\nPAIR_INLINE", ", class Table>\nPAIR_INLINE")
        body = _replace(body, "const Bank* ", "const Table* ")
        body = body.replace("table->first[0].quotient", "negative_modulus(table)")
        body = body.replace("w->first[0].quotient", "negative_modulus(w)")
        header = header[:template]+body+header[end:]
    line = "    run<false,4,512>(x,q,table,row);"
    header = _replace(header, line, "    stage_inverse(scratch,table,row,lane);\n"+line)
    return _replace(header, "run<true,4,512>(x,q,table,row);", "run<true,4,512>(x,q,scratch,row);")


CHECK = r"""
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <vector>
#include "original.cuh"
#include "gfn_pair_transform.cuh"

namespace {
using namespace pair_transform;
using namespace pair_transform::detail;
constexpr int lanes = 256;
constexpr int tiles = 1088;
constexpr int sentinel = 0x6b756b75;
static_assert(packet_start==17488 && sizeof(Bank)==sizeof(original::Bank));
static_assert(sizeof(TileWord)*tiles==17408);
static_assert(sizeof(Root)==8 && alignof(Bank)>=16);

template<int Stride>
void check_slots(int mask) {
    bool used[tiles][4]{};
    TileWord scratch[tiles]{};
    for (int lane=0; lane<lanes; ++lane) {
        S values[16];
        for (int i=0; i<16; ++i) {
            values[i] = lane*16+i+1;
            ScalarSlot addr{};
            if constexpr (Stride==16) addr = {vector_slot(lane,i,mask),i%4};
            else addr = scalar_slot<Stride>(lane,i,mask);
            assert(0<=addr.group && addr.group<tiles && 0<=addr.cell && addr.cell<4);
            assert(!used[addr.group][addr.cell]);
            used[addr.group][addr.cell] = true;
        }
        store_middle<Stride>(values,scratch,lane,mask);
    }
    for (int i=0; i<tiles; ++i)
        for (int j=0; j<4; ++j) {
            assert(used[i][j]==(i%17!=16));
            assert((scratch[i].v[j]!=0)==used[i][j]);
            if (!used[i][j]) scratch[i].v[j] = sentinel;
        }
    for (int lane=0; lane<lanes; ++lane) {
        S values[16]{};
        load_middle<Stride>(values,scratch,lane,mask);
        for (int i=0; i<16; ++i) assert(values[i]==lane*16+i+1);
    }
}

template<int Depth>
bool same_layer(const original::Bank* old, const TileWord* scratch, int row) {
    const auto control = original::detail::layer_roots<true,512,Depth>(old,row);
    const auto actual = layer_roots<true,512,Depth>(scratch,row);
    return !std::memcmp(control.group,actual.group,sizeof(control.group));
}

bool same_packet(const original::Bank* old, const TileWord* scratch, int row) {
    return scratch[inverse_pad(0)].v[0]==old->first[0].value &&
           negative_modulus(scratch)==old->first[0].quotient &&
           same_layer<0>(old,scratch,row) && same_layer<1>(old,scratch,row) &&
           same_layer<2>(old,scratch,row) && same_layer<3>(old,scratch,row);
}

void check_bank(const original::Bank& old, const Bank& bank) {
    constexpr size_t begin = packet_start*sizeof(Root);
    constexpr size_t end = begin+512*16*sizeof(Root);
    const auto* a = reinterpret_cast<const unsigned char*>(&old);
    const auto* b = reinterpret_cast<const unsigned char*>(&bank);
    assert(!std::memcmp(a,b,begin) && !std::memcmp(a+end,b+end,sizeof(Bank)-end));
    assert(std::all_of(a+begin,a+end,[](unsigned char v) { return v==0; }));
}

void check_row(const original::Bank* old, const Bank* bank, int row, S q,
               U& seed, U& damage, int& stale) {
    TileWord scratch[tiles];
    for (auto& word : scratch)
        for (S& x : word.v) x = sentinel;
    for (int lane=lanes-1; lane>=0; --lane)
        stage_inverse(scratch,bank,row,lane);
    for (int i=0; i<tiles; ++i) {
        if (i%17==16 && i/17<8) continue;
        for (S x : scratch[i].v) assert(x==sentinel);
    }
    assert(same_packet(old,scratch,row));
    for (int lane=0; lane<lanes; ++lane) {
        S input[16], control[16], actual[16];
        for (S& x : input) {
            seed = seed*1664525u+1013904223u;
            x = S(seed%U(q))-q/2;
        }
        std::memcpy(control,input,sizeof(input));
        std::memcpy(actual,input,sizeof(input));
        original::detail::run<true,4,512>(control,q,old,row);
        run<true,4,512>(actual,q,scratch,row);
        assert(!std::memcmp(actual,control,sizeof(actual)));
        if (lane==0) {
            // Reject inconsistent encodings before arithmetic. Broken
            // value/quotient pairs fall outside the signed range proof.
            const int bit = (row-512)%32;
            S& limb = scratch[inverse_pad(bit/4)].v[bit%4];
            limb ^= 1<<20;
            assert(!same_packet(old,scratch,row));
            damage |= 1u<<bit;
            limb ^= 1<<20;
            // A full neighboring packet is well formed, but stale.
            for (int j=0; j<8; ++j) stage_inverse(scratch,bank,row^1,j);
            assert(!same_packet(old,scratch,row));
            run<true,4,512>(input,q,scratch,row);
            stale += std::memcmp(input,control,sizeof(input))!=0;
            for (int j=0; j<8; ++j) stage_inverse(scratch,bank,row,j);
        }
    }
    stage_inverse(scratch,bank,row^1,7);
    assert(!same_packet(old,scratch,row));
}

void check_fields(int d, const U* qs) {
    U seed = 20261222, damage = 0;
    int stale = 0;
    for (int f=0; f<fields; ++f) {
        const U q = qs[f];
        std::vector<original::Bank> old(1);
        std::vector<Bank> bank(1);
        original::detail::make_roots(old.data(),q);
        make_roots(bank.data(),q);
        check_bank(old[0],bank[0]);
        bool seen[512]{};
        for (int block=0; block<512; ++block) {
            const int row = row_start(physical_row(block));
            assert(512<=row && row<1024 && !seen[row-512]);
            seen[row-512] = true;
            check_row(old.data(),bank.data(),row,S(q),seed,damage,stale);
        }
    }
    assert(damage==0xffffffffu && stale==fields*512);
    std::printf("d=%d packets=%d signed words=%d rejected mask=%08X stale changes=%d\n",
                d,fields*512,fields*512*lanes*16,damage,stale);
}
}

int main() {
    for (int mask : {0,4,8,12}) {
        check_slots<1>(mask);
        check_slots<16>(mask);
        check_slots<256>(mask);
    }
    bool banks[32]{};
    for (int lane=0; lane<8; ++lane) {
        assert(inverse_pad(lane)==17*lane+16);
        for (int j=0; j<4; ++j) {
            const int group = (4*inverse_pad(lane)+j)%32;
            assert(!banks[group]);
            banks[group] = true;
        }
    }
    TEST_FIELDS
}
"""


def host(folder, data, plans):
    from subprocess import run
    from gfn_discovery_parity_kernel import rounded
    from gfn_pair_connected import COMPILER

    source = data[rounded.LAYOUT]
    (folder/"original.cuh").write_text(source.replace("namespace pair_transform", "namespace original"))
    (folder/rounded.LAYOUT).write_text(layout(source))
    for name in (rounded.ARITHMETIC, "gfn_dither_ntt.h"):
        (folder/name).write_text(data[name])
    checks = []
    for p in plans:
        primes = ",".join(str(q) for q, *_ in p.fields)
        checks.append(f"const U q{p.d}[] = {{{primes}}}; check_fields({p.d},q{p.d});")
    path = folder/"check.cpp"
    path.write_text(_replace(CHECK, "TEST_FIELDS", "\n    ".join(checks)))
    binary = folder/"check"
    run([*COMPILER, "-I", folder, path, "-o", binary], check=True, timeout=45)
    run([binary], check=True, timeout=60)


def device(folder, data, mode, d):
    from gfn_discovery_parity_extremes import setup
    from gfn_discovery_parity_kernel import rounded
    from gfn_dither_columns_ptx import kernel_bodies

    def kernels(header):
        setup(folder, dict(data, **{rounded.LAYOUT: header}))
        with (folder/"cuda_runtime.h").open("a") as stream:
            stream.write("""
__device__ inline unsigned __funnelshift_l(unsigned lo, unsigned hi, unsigned s) {
    unsigned out;
    asm("shf.l.wrap.b32 %0, %1, %2, %3;" : "=r"(out) : "r"(lo), "r"(hi), "r"(s));
    return out;
}
""")
        return {name: ops for name, _, ops in kernel_bodies(folder, "#include <square.cu>\n")}

    original = kernels(data[rounded.LAYOUT])
    padded = kernels(layout(data[rounded.LAYOUT]))
    assert original.keys() == padded.keys() and len(padded)==7
    middle, = [name for name in padded if "middle" in name]
    assert all(original[key]==padded[key] for key in padded if key!=middle)
    before, after = original[middle], padded[middle]
    for op in ("bar.sync", "bar.warp.sync"):
        assert before[op]==after[op]==2
    assert after["ld.global.v4.s32"]==1
    assert after["st.shared.v4.b32"]==before["st.shared.v4.b32"]+1
    print(mode, d, "PTX original, padded", before.total(), after.total(),
          "padded loads", {k: v for k, v in after.items() if k.startswith("ld.")})


def main():
    from argparse import ArgumentParser
    from pathlib import Path
    from tempfile import TemporaryDirectory
    from gfn_discovery_ordinary import plan as other
    from gfn_discovery_parity_kernel import plan, sources
    from gfn_discovery_signed_branch import variant

    if not __debug__:
        raise RuntimeError("Enable the inverse root checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("test", choices=("host", "device"))
    args = cli.parse_args()
    plans = plan(), other()
    for mode in ("skipped", "shared"):
        with TemporaryDirectory() as tmp:
            if args.test=="host":
                print("Checking", mode)
                host(Path(tmp), variant(sources(plans[0]), mode), plans)
            else:
                for p in plans:
                    device(Path(tmp), variant(sources(p), mode), mode, p.d)


if __name__ == "__main__":
    main()
