"""Replay B's actual CUDA host launches against an SDK-free recorder."""

from hashlib import sha256
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_discovery_parity_launch as parity
import gfn_discovery_shift_launch as sdk
from gfn_discovery_match_preflight import DECLARATIONS
from gfn_family_packet_stream import SOURCE, DIGESTS
from gfn_family_spacing_check import WIDTHS, exponent, plan
from gfn_five_sources import _replace

CASES = r"""
int main() {
    resources();
    for (bool seen : queried) assert(seen);
    constexpr int span = 1 << 20;
    std::vector<unsigned> all_factors(span * num_spans);
    for (auto& m : all_factors) {
        const int bit = std::getchar();
        assert(bit == '0' || bit == '1');
        m = bit == '1' ? 3 : 1;
    }
    assert(std::getchar() == EOF);
    for (int test = 0; test < num_cases * num_spans; ++test) {
        const int width = widths[test / num_spans];
        const auto* factors = all_factors.data() + (test % num_spans) * span;
        const int first = (span-1)%width+1;
        int offset = 0, samples = 0, calls = 0, issued = 0;
        // Verify the launcher rejects a bad last factor before any work.
        std::vector<unsigned> broken(width, 1);
        broken.back() = 2;
        trace.clear();
        reject([&] { advance(image, broken.data(), width, true); });
        assert(trace.empty());
        while (offset < span) {
            const int end = offset + (offset ? width : first);
            assert(end <= span);
            ++samples;
            while (offset < end) {
                const int remaining = end-offset;
                const int n = width == 3168 && remaining > 1584 ? remaining-1584 : remaining;
                std::string expected = "F";
                for (int j = 0; j < n; ++j) {
                    expected += 'M';
                    const bool three = factors[offset+j] == 3;
                    if (j+1 < n) expected += three ? 'b' : 'a';
                    else expected += three ? "I3" : "I1";
                }
                trace.clear();
                const int before = transitions;
                advance(image, factors+offset, n, true);
                assert(trace == expected && transitions == before+n);
                assert(image.parity == planes[0] && image.next == planes[1]);
                offset += n;
                issued += int(trace.size());
                ++calls;
            }
            assert(offset == end && !events);
        }
        assert(issued == 2*span+2*calls);
        assert(samples == (span+width-1)/width);
        std::printf("Width, transitions, B calls, kernel launches %d %d %d %d\n",
                    width, samples, calls, issued);
    }
    assert(rejected == num_cases*num_spans && transitions == rejected*span);
}
"""


def recorder(widths=WIDTHS, spans=1):
    if not widths or spans < 1 or any(w < 2 or w % 2 for w in widths):
        raise ValueError("This recorder requires positive spans and even interval widths")
    source = parity.recorder().split("int main() {")[0]
    source = _replace(source, "#include <"+parity.HEADER+">", """
#include <cuda_runtime.h>
#include "gfn_family_column_link.cuh"
#include "gfn_both_segment.cuh"
""")
    source = _replace(source, "using namespace parity_segment;", "using namespace both_segment;")
    source = _replace(source, "pair_transform::size", "folded_transform::size")
    source = _replace(source, "kernels::middle", "reuse_transform::detail::both")
    for i in (1, 3):
        source = _replace(source, f"ring::pipeline<{i}>", f"column_entry::s{i}()")
    values = ", ".join(map(str, widths))
    config = f"""
constexpr int num_spans = {spans}, num_cases = {len(widths)};
constexpr int widths[num_cases] = {{{values}}};
"""
    return source+config+CASES


def record(source, body):
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, digest in DIGESTS.items():
            assert sha256((SOURCE/name).read_bytes()).hexdigest() == digest
        runtime = sdk.RUNTIME+sdk.WARP+sdk.EXTRA+sdk.SHUFFLE+sdk.HOST+DECLARATIONS
        runtime += """
__device__ inline unsigned __funnelshift_l(unsigned lo, unsigned hi, unsigned shift) {
    unsigned value;
    asm("shf.l.wrap.b32 %0, %1, %2, %3;" : "=r"(value) : "r"(lo), "r"(hi), "r"(shift));
    return value;
}
"""
        (folder/"cuda_runtime.h").write_text(runtime)
        (folder/"cooperative_groups.h").write_text(sdk.STUB)
        (folder/"recorder.cu").write_text(source)
        flags = [sdk.CLANG, "-std=c++17", "-I.", "-I", str(SOURCE), "-x", "cuda",
                 "--cuda-gpu-arch=sm_75", "-nocudainc", "-nocudalib", "--cuda-host-only", "-c"]
        for src in (folder/"recorder.cu", SOURCE/"gfn_family_column_link.cu"):
            run([*flags, src], cwd=folder, check=True, timeout=20)
        run(["/usr/bin/clang++", "recorder.o", "gfn_family_column_link.o", "-o", "launch"],
            cwd=folder, check=True, timeout=20)
        run([folder/"launch"], cwd=folder, input=body, text=True, check=True, timeout=20)


def main():
    assert WIDTHS == (1584, 2442, 3168)
    record(recorder(), exponent(plan().radix).digits(2)[1:])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable launch checks")
    main()
