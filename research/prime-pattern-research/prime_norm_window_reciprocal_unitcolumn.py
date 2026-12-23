"""Replay complete rolling groups with exact inverse outputs and a GMP endpoint."""

from pathlib import Path
import re
from subprocess import run
from tempfile import TemporaryDirectory

import prime_norm_window_reciprocal_unitroll as rolling
from prime_norm_window_reciprocal_slabcheck import PREAMBLE


ADAPTER = r"""
#include <coroutine>
#include <cstdlib>
#include "prime_norm_window_reciprocal_unitinput.hpp"
#include "prime_norm_window_reciprocal_unitlayout.hpp"

using uint2 = uint __attribute__((ext_vector_type(2)));
using uint4 = uint __attribute__((ext_vector_type(4)));
#define UNIT_STRIP 64
constexpr uint width = 512;
constexpr uint m = width*1014;
constexpr uint n = 2*m;
using Layout = paired::unit_layout::Layout<width, 1014, 1024>;

// Supply the exact three residues at the boundary checked independently
// in swizzlekernel.py. Every lane still suspends before row gathers.
namespace field0 {
constexpr uint slabHeight = width;
inline void slabColumn(uint *scratch, const uint *plane, const uint *, uint b, uint tid) {
    for (uint t = 0; t < 4; ++t) {
        uint a = tid+1024*t;
        scratch[a] = plane[a*width+b];
    }
}
"""
DRIVER = r"""
using Wide = __int128;

void checkPadding() {
    uint plane[4096]{};
    for (uint b : {0u, width-2, width-1}) {
        for (uint row = 4054; row < 4096; ++row) {
            atomic_uint failed = 0;
            plane[row] = 1;
            for (uint lane = 0; lane < 1024; ++lane) checkColumn(plane, &failed, b, lane);
            assert(failed == (row*width+b >= 4*m-1));
            plane[row] = 0;
        }
    }
}

void replay(uint seed, uint factor, bool alternating) {
    paired::unit_detail::Fixture<m> input(seed);
    // The dense central plateau has a closed convolution. Two unequal
    // impulses break reflection symmetry while keeping every digit valid.
    const long d = (1l<<34)+17;
    auto base = [=](uint i) { return alternating && (i & 1) ? -d : d; };
    for (uint i = 0; i < n; ++i) input.row[i] = base(i);
    const long left = -913801, right = 277;
    input.row[0] += left;
    input.row[n-1] += right;
    std::vector<uint> planes[3];
    for (auto& field : planes) field.resize(4096*width);
    for (uint i = 0; i < 2*n-1; ++i) {
        uint terms = std::min(i+1, 2*n-1-i);
        Wide raw = Wide(terms)*d*base(i);
        if (i < n) raw += 2*Wide(left)*base(i);
        if (i >= n-1) raw += 2*Wide(right)*base(i-n+1);
        if (!i) raw += left*left;
        if (i == n-1) raw += 2*left*right;
        if (i == 2*n-2) raw += right*right;
        for (uint j = 0; j < 3; ++j) {
            Wide residue = (raw%moduli[j]+moduli[j])*scales[j];
            planes[j][i] = uint(residue%moduli[j]);
        }
    }
    long u[9];
    std::copy(input.taps.begin(), input.taps.end(), u);
    std::vector<uint> words(Layout::tableWords(UNIT_STRIP));
    Layout::storeTable(words.data(), input.table, UNIT_STRIP);
    std::vector<uint2> table(words.size()/2);
    for (uint j = 0; j < table.size(); ++j) table[j] = {words[2*j], words[2*j+1]};
    std::vector<long> result(n, INT64_MAX);
    long4 edge[20]{};
    atomic_uint failed = 0;
    Args args{m, 9, factor, 0, m/256};
    // Run the origin group last to expose any cross-group dependencies.
    for (uint g = width/UNIT_STRIP; g-- > 0; ) {
        dispatch([&](uint tid) {
            return unitColumn(planes[0].data(), planes[1].data(), planes[2].data(), table.data(),
                              result.data(), &failed, args, u, edge, nullptr, nullptr, nullptr, g, tid);
        });
    }
    assert(!failed);
    std::vector<int64_t> row(n);
    for (uint a = 0; a < 2028; ++a)
        for (uint b = 0; b < width; ++b)
            row[a*width+b] = result[(a/4)*width*4+b*4+a%4];
    input.check(row.data(), factor, 1);
    printf("GMP factor %u alternating %u groups %u digits %u\n",
           factor, unsigned(alternating), width/UNIT_STRIP, n);
}

int main() {
    checkPadding();
    replay(360002079, 6, true);
    replay(207800361, 1, false);
}
"""


def source(extra="", driver=DRIVER):
    root = Path(__file__).parent
    slab = (root/"prime_norm_window_reciprocal_slab.metal").read_text()
    digit = re.search(r"(?ms)^inline uint slabDigitIndex\(.*?^}", slab).group()
    base = rolling.source().removesuffix(rolling.DRIVER)
    scheduler = PREAMBLE[PREAMBLE.index("struct Lane"):PREAMBLE.index("// Hold only")]
    column = Path(__file__).with_suffix(".metal").read_text()+"\n"+extra
    # Keep every row, thread and seam. Reduce the width from 4096 to
    # 512 to exercise two threshold tiles with one eighth the memory.
    column = re.sub(r"\b4095u?\b", "(width-1)", column)
    column = re.sub(r"\s*\[\[.*?\]\]", "", column)
    column = column.replace("kernel void ", "Lane ")
    column = re.sub(r"inline void (unitInverse|unitStore)\(", r"Lane \1(", column)
    column = re.sub(r"(?<!Lane )\b(unitInverse|unitStore)\([^;]+?\);",
                    r"for (Lane child = \g<0> child.step();) co_await std::suspend_always{};", column)
    column = re.sub(r"threadgroup (long|uint) (\w+)\[", r"static \1 \2[", column)
    column, replacements = re.subn(r"field[0-2]::slabColumn\(.*?\);",
                                    r"\g<0> co_await std::suspend_always{};", column)
    assert replacements == 3
    column = column.replace("threadgroup_barrier(mem_flags::mem_threadgroup);",
                            "co_await std::suspend_always{};")
    fields = "#define ALIGNED_UNIT 1\n"+digit+"\n}\nnamespace field1 = field0;\nnamespace field2 = field0;"
    arrays = []
    for name, values in (("moduli", rolling.MODULI), ("scales", rolling.SCALES)):
        arrays.append("const uint "+name+"[] = {"+", ".join(f"{x}u" for x in values)+"};")
    # System headers must precede the Metal address-space macros.
    headers, adapter = ADAPTER.split("using uint2", 1)
    return "\n".join([headers, base, scheduler, "using uint2"+adapter, fields, column, *arrays, driver])


def check(code):
    with TemporaryDirectory() as directory:
        exe = Path(directory)/"unitcolumn"
        run(["clang++", "-std=c++20", "-O1", "-Wall", "-Wextra", "-Werror",
             "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", str(Path(__file__).parent),
             "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib", "-lgmp",
             "-xc++", "-", "-o", exe], input=code, text=True, check=True)
        run([exe], check=True)


if __name__ == "__main__":
    check(source())
