"""Check the staged D=1 Metal fold, natural jitter table and swizzled output on CPU."""

from pathlib import Path
import re
from subprocess import run
from tempfile import TemporaryDirectory

import prime_norm_window_reciprocal_sixteenmetal as compact


DRIVER = r"""
using Wide = __int128;

uint natural(uint j) {
    return (j/16384)*16384+(j%4)*4096+(j%16384)/4;
}

unsigned endpoints = 0, outputDigits = 0, zeroChecks = 0, faults = 0;

void padding(const Args& a, uint *p, uint *q, uint *r) {
    uint live = 4*a.m-1;
    assert(live == liveCoefficients(a.m));
    std::vector<Word> raw(live+1);
    raw[live] = {1, 2, 3};
    verifyLift(p, q, r, raw.data(), a, live);
    assert(raw[live].lo == 1 && raw[live].mid == 2 && raw[live].hi == 3);
    for (uint j : {0u, 1u, 255u, 256u}) {
        for (uint mask = 0; mask < 8; ++mask) {
            p[live+j] = mask & 1;
            q[live+j] = mask & 2;
            r[live+j] = mask & 4;
            atomic_uint failed = 0;
            scalarPadding(p, q, r, &failed, a, j);
            assert(failed == uint(mask != 0));
            if (mask) ++faults;
            else ++zeroChecks;
        }
        p[live+j] = q[live+j] = r[live+j] = 0;
    }
    atomic_uint failed = 0;
    scalarPadding(nullptr, nullptr, nullptr, &failed, a, (1u << 24)-live);
    assert(!failed);
}

template<unsigned m>
void replay(uint seed) {
    using Input = paired::unit_detail::Fixture<m>;
    Input input(seed);
    constexpr uint n = 2*m, live = 2*n-1;
    if constexpr (m > 1024) {
        // Cross partial four-row blocks at the midpoint, with nonzero
        // samples on both sides of row and tile boundaries.
        for (uint i = 0; i < n; ++i)
            if (i%256 != 0 && i%256 != 255) input.row[i] = 0;
    }
    long u[9];
    std::copy(input.taps.begin(), input.taps.end(), u);
    for (uint factor : {1u, 3u, 6u}) {
        Args a{m, 9, factor, 0, Input::groups};
        auto row = input.row;
        for (uint step = 1; step <= (m > 1024 ? 1u : 2u); ++step) {
            std::vector<Wide> raw(live);
            for (uint i = 0; i < n; ++i) {
                if (!row[i]) continue;
                for (uint j = 0; j < n; ++j)
                    raw[i+j] += Wide(row[i])*row[j];
            }
            std::vector<uint> p(live+257), q(live+257), r(live+257);
            const Wide product = Wide(moduli[0])*moduli[1]*moduli[2];
            for (uint i = 0; i < live; ++i) {
                assert(-product < 2*raw[i] && 2*raw[i] < product);
                auto scaled = [&](uint k) {
                    Wide x = (raw[i]%moduli[k]+moduli[k])*scales[k];
                    return uint(x%moduli[k]);
                };
                p[i] = scaled(0);
                q[i] = scaled(1);
                r[i] = scaled(2);
            }
            padding(a, p.data(), q.data(), r.data());
            auto words = input.table.data();
            long4 edge[23];
            std::vector<long> result(((n+16383)/16384)*16384, INT64_MAX);
            group(128, 4, [&](uint lane) {
                streamSeams(p.data(), q.data(), r.data(), words, result.data(), a, u, edge, lane);
            });
            for (uint k = a.groups; k-- > 0; )
                group(256, 4, [&](uint lane) {
                    streamTiles(p.data(), q.data(), r.data(), words, result.data(), a, u, edge, lane, k);
                });
            for (uint j = 0; j < result.size(); ++j) {
                uint i = natural(j);
                if (i >= n) {
                    assert(result[j] == INT64_MAX);
                } else {
                    assert(result[j] != INT64_MAX);
                    row[i] = result[j];
                    ++outputDigits;
                }
            }
            input.check(row.data(), factor, step);
            ++endpoints;
        }
    }
}

int main() {
    constexpr uint production = 2*1014*4096;
    for (uint i = 0; i < production; ++i) {
        uint j = unitPosition(i);
        assert(j < production && natural(j) == i);
    }
    for (uint seed : {360002079u, 207800361u}) {
        replay<23>(seed);
        replay<255>(seed);
        replay<256>(seed);
        replay<257>(seed);
        replay<513>(seed);
    }
    replay<6*4096>(166133760u);
    printf("GMP endpoints %u, digits %u, production addresses %u, zero checks %u, faults %u\n",
           endpoints, outputDigits, production, zeroChecks, faults);
    printf("shared member bytes %zu %zu\n",
           sizeof(Window<259>)+518*sizeof(Pieces)+68*sizeof(uint)+256*sizeof(int2),
           sizeof(Window<13>)+13*sizeof(long2)+15*sizeof(Pieces)+12*sizeof(long));
}
"""


def source():
    seam = Path(__file__).with_suffix(".metal").read_text()
    seam = re.sub(r"\s*\[\[.*?\]\]", "", seam)
    seam = re.sub(r"^    threadgroup (.*;)$", r"    static \1", seam, flags=re.MULTILINE)
    pieces = ['#include "prime_norm_window_reciprocal_unitinput.hpp"', "#define UNIT_STAGED 1",
              compact.source().removesuffix(compact.DRIVER), seam]
    for name, values in (("moduli", compact.MODULI), ("scales", compact.SCALES)):
        pieces.append("const uint "+name+"[] = {"+", ".join(f"{x}u" for x in values)+"};")
    return "\n".join(pieces+[DRIVER])


if __name__ == "__main__":
    with TemporaryDirectory() as directory:
        exe = Path(directory)/"unitstage"
        run(["clang++", "-std=c++20", "-O1", "-Wall", "-Wextra", "-Werror",
             "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", str(Path(__file__).parent),
             "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib", "-lgmp",
             "-xc++", "-", "-o", exe], input=source(), text=True, check=True)
        run([exe], check=True)
