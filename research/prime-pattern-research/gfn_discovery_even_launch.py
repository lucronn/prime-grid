"""Record K and single-dot T4 launch arguments, scale changes and event order on the host."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_discovery_parity_launch as parity
from gfn_discovery_match_preflight import DECLARATIONS
from gfn_discovery_shift_launch import CLANG, EXTRA, HOST, RUNTIME, SHUFFLE, STUB, WARP
from gfn_five_sources import _replace


SCALE = r"""
    const bool entering = kernel == reinterpret_cast<const void*>(even_scale::convert<true>);
    if (entering || kernel == reinterpret_cast<const void*>(even_scale::convert<false>)) {
        assert(arm == 1 && args.size() == 2 && args[0] == image.input && args[1] == alarm);
        assert(grid.x == 8192 && grid.y == 11 && grid.z == 1);
        assert(block.x == 256 && block.y == 1 && block.z == 1);
        trace += entering ? 'E' : 'X';
        args.clear();
        return 0;
    }
"""


EVENTS = r"""
int cudaEventRecord(cudaEvent_t e) {
    assert(events == 4 && uintptr_t(e) >= 1 && uintptr_t(e) <= 4);
    trace += "[<>]"[uintptr_t(e)-1];
    return 0;
}
int cudaEventSynchronize(cudaEvent_t e) { assert(uintptr_t(e) == 4); trace += '!'; return 0; }
int cudaEventDestroy(cudaEvent_t e) { assert(uintptr_t(e) == unsigned(events--)); return 0; }
int cudaDeviceSynchronize() { trace += '|'; return 0; }
int cudaMemset(void* p, int value, size_t bytes) {
    assert(p == alarm && value == 0 && bytes == sizeof(unsigned));
    trace += '0';
    return 0;
}
int cudaMemcpy(void* dst, const void* src, size_t bytes, cudaMemcpyKind kind) {
    assert(kind == cudaMemcpyDeviceToHost && src == alarm && bytes == sizeof(unsigned));
    *static_cast<unsigned*>(dst) = alarm_value;
    trace += '?';
    return 0;
}

namespace cadence { double clock_ms() { trace += '#'; return 0; } }
namespace {
using U = unsigned;
#include "parity_schedule.h"
constexpr int length = parity_transform::size, fields = parity_transform::fields;
constexpr int d = ordinary_constants::multiplier;
static_assert(d == 484 || d == 538);
static_assert(warm == 28 && mixed == 1584 && plain == 1537);
struct Experiment { U factors[2][mixed]; int triples[2]; };
void check(int status) { parity_segment::checked(status); }
void require(bool ok, const char* msg) { if (!ok) throw std::runtime_error(msg); }
"""


CASES = r"""
template<bool Short, class Engine>
void inspect(Engine start, void (*resources)(), const Experiment* trial) {
    arm = Short;
    bank = start.roots;
    for (limited = 0; limited < 7; ++limited) reject(resources);
    limited = -1;
    for (bool& flag : queried) flag = false;
    for (bool& flag : opted) flag = false;
    resources();
    for (bool flag : queried) assert(flag);

    const U bad[] = {1,3,2};
    auto alias = start;
    alias.next = alias.parity;
    reject([&] { advance(alias,bad,2,true); });
    reject([&] { advance(start,bad,0,true); });
    reject([&] { advance(start,bad,3,true); });
    assert(trace.empty());
    fail_cooperative = true;
    reject([&] { advance(start,bad,2,true); });
    fail_cooperative = false;
    assert(trace == "FM" && transitions == 0 && start.parity == planes[0]);
    if constexpr (Short) {
        alarm_value = 1;
        reject(require_clean);
        alarm_value = 0;
    }

    // Each scored interval starts from the restored warm image.
    for (int phase : {-1,0,1}) {
        const int n = phase < 0 ? warm : counts[phase];
        std::string expected = "F";
        int triples = 0;
        for (int i = 0; i < n; ++i) {
            const bool triple = phase != 1 && exponent_bits[1+(phase == 0 ? warm : 0)+i] == '1';
            triples += triple;
            expected += 'M';
            if (i+1 == n) expected += triple ? "I3" : "I1";
            else expected += triple ? 'b' : 'a';
        }
        auto live = start;
        trace.clear();
        transitions = 0;
        if (phase < 0) {
            assert(triples == (d == 484 ? 11 : 18));
            run_warm<Short>(live);
            if (Short) expected = "0E"+expected+"X?";
        } else {
            assert(triples == trial->triples[phase]);
            run_interval<Short>(live,phase,trial);
            expected = Short ? "|#[0E<"+expected+">X]!?" : "|#["+expected+"]!";
        }
        assert(trace == expected && transitions == n && events == 0 && args.empty());
        assert(live.parity == planes[n%2] && live.next == planes[1-n%2]);
        assert(live.input == start.input && live.work == start.work);
        assert(live.draws == start.draws && live.roots == start.roots);
        for (char event : trace)
            if (std::strchr("FMI13abEX", event)) ++launches;
    }
    trace.clear();
    transitions = 0;
}
} // namespace

int main() {
    Experiment experiment{};
    auto* trial = &experiment;
    prepare(trial);
    inspect<false>(image, parity_segment::resources, trial);
    folded_segment::Buffers challenger{image.input, image.work,
        reinterpret_cast<const folded_segment::Bank*>(0x60000000u), image.draws, planes[0], planes[1]};
    inspect<true>(challenger, folded_segment::resources, trial);
    std::printf("d=%d K/B warm, mixed (%d triples), plain, %d launches, %d rejections\n",
                d, trial->triples[0], launches, rejected);
}
"""


def recorder(data):
    """Use the original CUDA stubs with one seven-kernel table per arm."""
    source = parity.recorder().split("int cudaEventRecord(")[0]
    source = source.replace("pair_transform::", "parity_transform::")
    source = source.replace("ring::pipeline", "parity_ring::pipeline")
    source = _replace(source, "using namespace parity_segment;", """
#include <gfn_skipped_segment.cuh>
#include <gfn_even_scale.cuh>
#include <gfn_discovery_ordinary_constants.h>
using namespace parity_segment;
int arm = 0, limited = -1;
const void* bank = nullptr;
unsigned* const alarm = reinterpret_cast<unsigned*>(0x70000000u);
unsigned alarm_value = 0;""")
    table = source[source.index("const void* const functions"):source.index("constexpr int lanes")]
    control = table[table.index("{"):table.index("};")+1]
    short = control.replace("kernels::", "folded_segment::kernels::")
    short = short.replace("parity_ring::", "folded_ring::").replace("direct_exit::", "folded_exit::")
    source = _replace(source, table, "const void* const functions[][7] = {"+control+", "+short+"};\n")
    source = _replace(source, "functions[i]", "functions[arm][i]")
    source = _replace(source, "short_grid && id == 6 ? 0 : resident[id]", "resident[id] - (id == limited)")
    source = _replace(source, "assert(*static_cast<const Bank**>(a[1]) == image.roots);",
                      "assert(std::memcmp(a[1], &bank, sizeof(bank)) == 0);")
    source = source.replace("image.roots", "bank")
    marker = 'extern "C" int cudaLaunch(const void* kernel) {'
    source = _replace(source, marker, marker+SCALE)
    return source+schedule(data)+CASES


def schedule(data):
    """Extract the two warm prefixes, score factors, conversions and timed region verbatim."""
    common = data["gfn_discovery_skipped_common.cuh"]
    prepare = data["gfn_discovery_match_prepare.cuh"]
    unit = data["gfn_discovery_match_trial.cu"]
    counts = common[common.index("constexpr int warm"):common.index("constexpr int wraps")]
    start = common.index("    for (int phase=0;", common.index("check(cudaMemcpyToSymbol("))
    factors = common[start:common.index("    trial->references();")]
    start = prepare.index("    U multipliers[33]")
    control = prepare[start:prepare.index("    for (int phase=0;", start)]
    convert = unit[unit.index("template<bool Forward>"):unit.index("struct Challenger")]
    prefix = unit[unit.index("        U prefix[warm]"):unit.index("        for (int phase=0;")]
    short = unit[unit.index("            convert<true>"):unit.index("            require(live.parity")]
    timed = unit[unit.index("    parity_segment::Event first"):unit.index("    const double after")]
    return f"""
{counts}
{EVENTS}
{convert}
void prepare(Experiment* trial) {{
{factors}
}}

template<bool Short, class Engine>
void run_warm(Engine& live) {{
    if constexpr (Short) {{
        struct {{ U* image; }} image{{live.input}};
{prefix}
{short}
    }} else {{
{control}
        parity_segment::advance(live,multipliers,warm,true);
    }}
}}

template<bool Short, class Engine>
void run_interval(Engine& live, int phase, const Experiment* trial) {{
{timed}
}}
"""


def check(data):
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, source in data.items():
            (folder/name).write_text(source)
        (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA+SHUFFLE+HOST+DECLARATIONS)
        (folder/"cooperative_groups.h").write_text(STUB)
        run([CLANG, "-std=c++17", "-I.", "-x", "cuda", "--cuda-gpu-arch=sm_75", "-nocudainc",
             "-nocudalib", "--cuda-host-only", "-c", "-", "-o", "launch.o"], cwd=folder,
            input=recorder(data), text=True, check=True, timeout=20)
        run(["/usr/bin/clang++", "launch.o", "-o", "launch"], cwd=folder, check=True, timeout=20)
        run([folder/"launch"], cwd=folder, check=True, timeout=5)


if __name__ == "__main__":
    from gfn_discovery_even_t4 import configuration

    for d in (484, 538):
        check(configuration(d).payload())
