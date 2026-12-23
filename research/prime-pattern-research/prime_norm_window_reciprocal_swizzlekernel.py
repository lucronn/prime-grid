"""Replay the aligned entry, in-place height and both width inverses on CPU."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import prime_norm_window_reciprocal_sharedentry as entry
from prime_norm_window_reciprocal_slabcheck import PREAMBLE, translated_source
from prime_norm_window_reciprocal_swizzle import M


TILE = r"""
struct alignas(8) uint2 { uint x, y; };
struct Tile {
    uint group;
    uint2 pairs[16384] = {};
    bool loaded[16384] = {}, stored[32768] = {};
    uint reads = 0;

    // Both orders occupy the same 64-word tile. Retain only this
    // group's 512 tiles and reject every access to a different group.
    uint local(uint i) const {
        assert(i/(512*4096) == group/64 && (i/64)%64 == group%64);
        return 64*((i/4096)%512) + i%64;
    }
    const uint2* operator+(uint i) {
        uint pos = local(i);
        assert(pos%2 == 0 && !loaded[pos/2]);
        loaded[pos/2] = true;
        ++reads;
        return pairs+pos/2;
    }
    uint& word(uint pos) {
        return pos%2 ? pairs[pos/2].y : pairs[pos/2].x;
    }
    uint& operator[](uint i) {
        uint pos = local(i);
        assert(reads == 16384 && !stored[pos]);
        stored[pos] = true;
        return word(pos);
    }
};

struct PostSlab {
    uint group;
    uint words[4096][8] = {};
    bool seen[4096][8] = {};
    uint source[512][8] = {}, scatter[512][8] = {};
    uint operator[](uint i) {
        assert(i < (1u << 24) && (i/4096)%512 == group);
        uint q = i/(512*4096), b = (i/8)%8, v = 8*((i/64)%64)+i%8;
        uint u = q+8*v;
        assert(!seen[u][b]);
        seen[u][b] = true;
        return words[u][b];
    }
    uint firstRead(uint t, uint k, uint i) {
        source[t][k] = i;
        return (*this)[i];
    }
    uint firstSlot(uint t, uint k, uint i) {
        scatter[t][k] = i;
        return i;
    }
    void checkOctets() const {
        bool touched[4096] = {};
        for (uint warp = 0; warp < 512; warp += 32) {
            for (uint k = 0; k < 8; ++k) {
                uint banks = 0;
                for (uint t = warp; t < warp+32; ++t) {
                    // Each aligned eight-lane group covers one full sector.
                    // The seen array also excludes repeated input addresses.
                    uint base = source[t-t%8][k];
                    assert(base%8 == 0 && source[t][k] == base+t%8);
                    uint index = scatter[t][k];
                    assert(index < 4096 && !touched[index]);
                    touched[index] = true;
                    banks |= 1u << (index%32);
                }
                assert(banks == ~0u);
            }
        }
    }
    void resetReads() {
        for (auto& row : seen) for (auto& hit : row) {
            assert(hit);
            hit = false;
        }
    }
};
"""


CHECK_HEIGHT = r"""
template<class Kernel> void checkHeight(Kernel square, uint p, uint omega) {
    uint powers[8192];
    uint rho = power(omega, 4096, p);
    uint entry = power(1ul << 32, p-2, p);
    uint scale = ulong(power(entry, 3, p))*4096%p;
    ulong high = (1ul << 32)%p, low = high;
    for (uint i = 0; i < 4096; ++i) {
        powers[i] = high;
        powers[i+4096] = low;
        high = high*rho%p;
        low = low*omega%p;
    }
    uint checked = 0;
    for (uint group : {0u, 1u, 71u, 247u, 511u}) {
        Tile slab{group};
        uint expected[8][4096] = {};
        for (uint v = 0; v < 8; ++v) {
            uint u = group/64 + 8*(8*(group%64)+v);
            ulong wrap = power(rho, u, p);
            auto digit = [=](uint b) { return p-1-137*u-211*b; };
            auto active = {0u, 1u, 2u, 7u, 8u, 63u, 255u, 256u, 511u, 512u, 1023u,
                           1024u, 2048u, 3071u, 4094u, 4095u};
            for (uint b : active) {
                slab.word(64*(b/8)+v*8+b%8) = ulong(digit(b))*entry%p;
                for (uint a : active) {
                    ulong term = ulong(digit(b))*digit(a)%p;
                    if (a+b >= 4096) term = term*wrap%p;
                    uint& out = expected[v][(a+b)%4096];
                    out = (out+term*scale%p)%p;
                }
            }
        }
        dispatchHeight([&](uint t){ return square(slab, powers, group, t); });
        for (uint b = 0; b < 4096; ++b) {
            for (uint v = 0; v < 8; ++v) {
                uint pos = 8*b+v;
                assert(slab.stored[pos] && slab.word(pos) == expected[v][b]);
                ++checked;
            }
        }
    }
    printf("height field %u, checked %u\n", p, checked);
}
"""


CHECK_INVERSE = r"""
template<class Column, class Leave>
void checkInverse(Column column, Leave leave, uint p, uint omega) {
    uint powers[4096], inverse[4096];
    uint rho = power(omega, 4096, p);
    ulong forward = (1ul << 32)%p, value = 1;
    for (uint i = 0; i < 4096; ++i) {
        powers[i] = forward;
        inverse[(4096-i)%4096] = value;
        forward = forward*rho%p;
        value = value*rho%p;
    }
    auto active = {0u, 1u, 2u, 7u, 8u, 63u, 64u, 127u, 255u, 511u, 512u, 1023u,
                   1024u, 2048u, 3071u, 4095u};
    uint checked = 0;
    for (uint group : {0u, 219u, 511u}) {
        PostSlab source{group};
        Buffer<uint> result{Row, group, 4096, 1u << 24};
        for (uint u : active)
            for (uint b = 0; b < 8; ++b)
                source.words[u][b] = p-1-37*group-113*u-307*b;
        dispatchHeight([&](uint t){ return leave(source, result, powers, group, t); });
        source.resetReads();
        uint scratch[4098];
        scratch[0] = scratch[4097] = 0xface1234u;
        for (uint b = 0; b < 8; ++b) {
            uint fences = dispatchHeight([&](uint t){ return column(scratch+1, source, powers, 8*group+b, t); });
            assert(fences == 7);
            source.checkOctets();
            assert(scratch[0] == 0xface1234u && scratch[4097] == 0xface1234u);
            for (uint a = 0; a < 4096; ++a) {
                ulong expected = 0;
                for (uint u : active)
                    expected += ulong(source.words[u][b])*inverse[(a*u)%4096]%p;
                assert(result.data[8*a+b] == expected%p && scratch[a+1] == expected%p);
                ++checked;
            }
        }
        source.resetReads();
    }
    printf("inverse field %u, paired comparisons %u, warp access checks %u, fences 7\n",
           p, checked, checked/32);
}
"""


def cpu_source():
    # Reuse the dense signed-entry reference. Convert each physical
    # four-row packet back to a logical row and column independently.
    code = entry.cpu_source()
    code = code.replace(f"const uint live = {entry.LIVE};", f"const uint live = {2*M};")
    code = code.replace("long value = row[i];", """
        assert(i < 2028u*4096);
        i = ((i/16384)*4+i%4)*4096+(i/4)%4096;
        long value = row[i];""")

    # Entry has 512 lanes. The height and both inverse paths have 1024.
    scheduler = PREAMBLE[PREAMBLE.index("template<class F> void dispatch"):PREAMBLE.index("// Hold only")]
    scheduler = scheduler.replace("void dispatch(", "uint dispatchHeight(")
    scheduler = scheduler.replace("if (!waiting) break;", "if (!waiting) return round;")
    boundary = code.index("#define SIXTEEN")
    code = code[:boundary]+TILE+scheduler+code[boundary:]
    code = code.replace("inline void slabColumn(", "Lane slabColumn(")
    code = code.replace("Lane slabColumn(threadgroup uint *scratch, Buffer<uint>& slab,",
                        "Lane slabColumn(threadgroup uint *scratch, PostSlab& slab,")
    # Observe the addresses computed in the actual first octet of each field.
    for array, index, observed in (("slab", "slabPostHeightIndex(q, b, d+64*k)", "slab.firstRead(tid, k, {})"),
                                   ("scratch", "slabColumnSlot(d+64*k, q)", "scratch[slab.firstSlot(tid, k, {})]")):
        access = f"{array}[{index}]"
        assert code.count(access) == 3
        code = code.replace(access, observed.format(index))
    slab = translated_source()
    height = slab[slab.index("Lane slabSquare"):slab.index("Lane slabLeave")]
    height = height.replace("Buffer<uint>& slab", "Tile& slab")
    leave = slab[slab.index("Lane slabLeave"):].replace("Buffer<uint>& slab", "PostSlab& slab")
    code = code.replace("#undef SCALAR_PRIME", height+leave+"\n#undef SCALAR_PRIME")
    code = code.replace("int main() {", CHECK_HEIGHT+CHECK_INVERSE+"\nint main() {")
    checks = [f"checkHeight(field{i}::slabSquare, primes[{i}], omegas[{i}]);" for i in range(3)]
    for i in range(3):
        checks.append(f"checkInverse(field{i}::slabColumn, field{i}::slabLeave, primes[{i}], omegas[{i}]);")
    return "#define ALIGNED_UNIT 1\n"+code.rsplit("}", 1)[0]+"\n".join(checks)+"\n}\n"


if __name__ == "__main__":
    with TemporaryDirectory() as temp:
        exe = str(Path(temp)/"swizzlekernel")
        run(["clang++", "-std=c++20", "-O0", "-x", "c++", "-", "-o", exe],
            text=True, input=cpu_source(), check=True)
        run([exe], check=True)
