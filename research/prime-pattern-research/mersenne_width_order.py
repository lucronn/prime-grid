"""Move the Good-Thomas row permutation to the width side of separate buffers."""

import subprocess
from tempfile import TemporaryDirectory

from mersenne_native_build import PRPLL

# The physical line is determined by the logical binary line and the odd row.
# One lane in carryFused reuses it for every digit and for both fields.
ROW = """u32 widthStorageLine(u32 line) {
  return line % PFA_BH + PFA_BH * ((line * PFA_BHINV) % PFA);
}"""


def patch(src, *, paired=False):
    """Apply only to scratch sources after the native arithmetic patches."""
    base = (src / "base.cl").read_text()
    middle = (src / "middle.cl").read_text()
    inverse = (src / "fftmiddleout.cl").read_text()
    index = "#define MIDDLE_IN_INDEX(i, y) pfaInIndex(i, y)"
    if base.count(index) != 1:
        raise ValueError("unknown line permutation")
    gate = "REORDER_LINES && " if paired else ""
    definition = f"""#if {gate}!INPLACE && FFT_TYPE == 1 && (MIDDLE == 9 || MIDDLE == 10 || MIDDLE == 11)
#define WIDTH_STORAGE_ORDER 1
{ROW}
#define MIDDLE_IN_INDEX(i, y) (i)
#else
{index}
#endif"""
    base = base.replace(index, definition)
    for element in ("T2_GF61", "F2_GF31"):
        for signature in (f"readCarryFusedLine(CP({element}) in, {element} *u",
                          f"writeCarryFusedLine({element} *u, P({element}) out"):
            start = f"void OVERLOAD {signature}, u32 line, u32 me) {{"
            if middle.count(start) != 2:
                raise ValueError("unknown separate-buffer accessors")
            # The first definition in each pair is the separate-buffer path.
            middle = middle.replace(start, start + """
#if WIDTH_STORAGE_ORDER
  line = widthStorageLine(line);
#endif""", 1)
    # Without a local transpose, suppress the old explicit inverse rotation too.
    for bits, rotate in ((31, "!MIDDLE_OUT_LDS_TRANSPOSE || MIDDLE > 16"),
                         (61, "!MIDDLE_OUT_LDS_TRANSPOSE")):
        call = f"pfaMiddleOut(u, y, x, trig{bits}, {rotate});"
        if inverse.count(call) != 1:
            raise ValueError("unexpected inverse rotation")
        inverse = inverse.replace(call, f"""#if WIDTH_STORAGE_ORDER
  pfaMiddleOut(u, y, x, trig{bits}, false);
#else
  {call}
#endif""")
    return {"base.cl": base, "middle.cl": middle, "fftmiddleout.cl": inverse}


def accessors(middle, element):
    """Compile the actual four separate-buffer functions with tagged words."""
    def body(name):
        pos = middle.index("void OVERLOAD " + name)
        return middle[pos:middle.index("\n}", pos)+2]

    return "\n".join((body(f"writeCarryFusedLine({element}"),
                      body(f"readMiddleInLines({element}"),
                      body(f"writeMiddleOutLines(P({element})"),
                      body(f"readCarryFusedLine(CP({element})")))


HOST = r"""
#include <cstdio>
#include <cstdint>
#include <vector>
using u32 = uint32_t;
using i32 = int32_t;
using F2_GF31 = u32;
using T2_GF61 = u32;
#define OVERLOAD
#define P(T) T*
#define CP(T) const T*
#define FFTSTORE(p, v) (*(p) = (v))
#define FFTLOAD(p) (*(p))
#define MIDDLE_IN_INDEX(i, y) (i)
#define WIDTH_STORAGE_ORDER 1
#define PAD_SIZE 0
constexpr u32 WIDTH = 1024, SMALL_HEIGHT = 512, NW = 8, G_W = WIDTH/NW, OUT_WG = 128;

template<unsigned MIDDLE, unsigned PFA, unsigned PFA_BHINV, unsigned OUT_SIZEX>
struct Geometry {
    static constexpr unsigned PFA_M2 = MIDDLE/PFA;
    static constexpr unsigned PFA_BH = SMALL_HEIGHT*PFA_M2;
    static constexpr unsigned height = MIDDLE*SMALL_HEIGHT;
    static constexpr unsigned sizeY = OUT_WG/OUT_SIZEX;

    @DEFINITIONS@

    bool test() {
        std::vector<u32> memory(height*WIDTH);
        u32 v[16];
        for (u32 g = 0; g < height; ++g) {
            for (u32 me = 0; me < G_W; ++me) {
                for (u32 j = 0; j < NW; ++j) v[j] = 1 + g*WIDTH + me + j*G_W;
                writeCarryFusedLine(v, memory.data(), g, me);
            }
        }
        for (u32 x = 0; x < SMALL_HEIGHT; ++x) {
            for (u32 y = 0; y < WIDTH; ++y) {
                readMiddleInLines(v, memory.data(), x, y, 0, 1);
                for (u32 i = 0; i < MIDDLE; ++i) {
                    u32 g = pfaInIndex(i, x)*SMALL_HEIGHT + x;
                    if (v[i] != 1 + g*WIDTH + y) return false;
                }
            }
        }
        // Use disjoint negative tags, so stale forward words cannot pass.
        for (u32 x = 0; x < SMALL_HEIGHT; ++x) {
            for (u32 y = 0; y < WIDTH; ++y) {
                for (u32 i = 0; i < MIDDLE; ++i) {
                    u32 g = pfaInIndex(i, x)*SMALL_HEIGHT + x;
                    v[i] = ~(g*WIDTH + y);
                }
                u32 offset = (x % OUT_SIZEX)*sizeY + y % sizeY;
                writeMiddleOutLines(memory.data()+offset, v, y/sizeY, x/OUT_SIZEX, 0, 1);
            }
        }
        for (u32 g = 0; g < height; ++g) {
            for (u32 me = 0; me < G_W; ++me) {
                readCarryFusedLine(memory.data(), v, g, me);
                for (u32 j = 0; j < NW; ++j)
                    if (v[j] != ~(g*WIDTH + me + j*G_W)) return false;
            }
        }
        return true;
    }
};
int main() {
    return !(@CASES@);
}
"""


def traffic():
    """Count requested 32-byte sectors per aligned T4 warp, assuming vector accesses."""
    for sx in (16, 8, 4):
        sy = 128//sx
        for pair_bytes in (8, 16):
            # A warp transposes a local rectangle from contiguous x to contiguous y.
            load = [(t//sx)*1024 + (t % sx) for t in range(32)]
            store = [(t % sx)*sy + t//sx for t in range(32)]
            # Carry and tail read the transpose in runs of sy elements.
            consumer = [(t//sy)*1280 + t % sy for t in range(32)]
            sectors = [len({i*pair_bytes//32 for i in row}) for row in (load, store, consumer)]
            assert len(set(store)) == 32
            assert sectors == [pair_bytes, max(pair_bytes, sx), pair_bytes]
            print("tile", sx, sy, "bytes", pair_bytes, "sectors", sectors)


def check():
    src = PRPLL / "src/cl"
    original = (src / "base.cl").read_text()
    begin = original.index("u32 pfaInIndex(")
    oracle = original[begin:original.index("\n}", begin)+2]
    patched = patch(src)
    rows = []
    for m, r in ((9, 9), (10, 5), (11, 11)):
        inv = pow(512*(m//r), -1, r)
        for sx in (8, 16):
            rows.append(f"Geometry<{m},{r},{inv},{sx}>().test()")
    with TemporaryDirectory() as directory:
        for element in ("F2_GF31", "T2_GF61"):
            definitions = "\n".join((oracle, ROW, accessors(patched["middle.cl"], element)))
            code = HOST.replace("@DEFINITIONS@", definitions).replace("@CASES@", " && ".join(rows))
            subprocess.run(["clang++", "-std=c++17", "-O2", "-xc++", "-", "-o", "check"],
                           cwd=directory, input=code, text=True, check=True, timeout=15)
            subprocess.run(["./check"], cwd=directory, check=True, timeout=10)
            print(element, "verified 9M, 10M and 11M at widths 8 and 16 in both directions")


if __name__ == "__main__":
    check()
    traffic()
