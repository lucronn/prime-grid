"""Build an offline PTX prototype of the 40-block peer schedule on public plans."""

from contextlib import redirect_stdout
from hashlib import sha256
from pathlib import Path
from struct import pack
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

from gfn_carry_center_ptx import INTRINSICS
from gfn_discovery_mont_pair import FUNNEL
from gfn_dither_device import initializer
from gfn_family_column import HEADER, TABLE, profiles
from gfn_family_packet_stream import DIGESTS
from gfn_family_peer import instruction_keys, plans
from gfn_five_sources import _replace
from gfn_fourth_link import panels, port_data
from gfn_skip_signal import HELPERS


# The extra launch argument is a private, 32-byte aligned 40-word global buffer.
# A cooperative launch must make all 40 blocks resident. No overlapping reuse.
RESET = """
    if (lane == 640) progress[id] = 0;
    grid.sync();
"""

HANDOFF = """
        const U word = dispatch_words[id][epoch];
        if (epoch) {
            __syncthreads();
            if (lane < 96) {
                const U key = (word >> 8) & 31u;
                const U tag = dispatch_words[key][lane < 32 ? 144 : 145];
                // The publisher never polls. Warp zero covers peer IDs 8..39.
                // Warp one covers 0..7. The ninth bit in the low mask is a flag.
                if (lane == 64 && (tag & 256u)) {
                    publish(progress+id,U(epoch));
                }
                if (lane < 40 && ((tag >> (lane & 31)) & 1u)) {
                    const int peer = lane < 32 ? lane+8 : lane-32;
                    if (peer != id) {
                        while (observe(progress+peer) < U(epoch)) {}
                    }
                }
            }
            __syncthreads();
        }"""


def generate(source, blocks):
    data = source.copy()
    assert sha256(data[TABLE].encode()).hexdigest() == DIGESTS["gfn_family_column.inc"]
    data[TABLE] = initializer(initializer(row) for row in blocks)
    header = source[HEADER]
    helpers = HELPERS.split("template<int Count")[0].replace("PAIR_INLINE", "OCTET_INLINE")
    marker = "template<int A>\n__global__ void __launch_bounds__(block_threads,1) pipeline("
    header = _replace(header, marker, helpers+marker)
    header = _replace(header, "uint8_t* next) {", "uint8_t* next, U* progress) {")
    header = _replace(header, "    S edge_slope = 0;", RESET+"    S edge_slope = 0;")
    cut = "        if (epoch) grid.sync();\n        const U word = dispatch_words[id][epoch];"
    data[HEADER] = _replace(header, cut, HANDOFF)
    assert data[HEADER].count("grid.sync();") == 1
    assert data[HEADER].split(HANDOFF)[1] == source[HEADER].split(cut)[1]
    unit = source["square.cu"]
    for factor in (1, 3):
        start = f"template __global__ void ring::pipeline<{factor}>("
        line, = [line for line in unit.splitlines() if line.startswith(start)]
        assert line.endswith("uint8_t*);")
        unit = _replace(unit, line, line[:-2]+", unsigned*);")
    data["square.cu"] = unit
    return data


def check_lanes(blocks, waits):
    """Run the literal handoff with instrumented host functions for every block and lane."""
    source = r"""
#include <cassert>
#include <cstdint>
#include <cstdio>

using U = unsigned;
constexpr U dispatch_words[40][152] = PACKED;
U progress[40];
int epoch, lane, id, barriers;
uint64_t mask;
bool published;

void __syncthreads() { ++barriers; }

void publish(U* ptr, U value) {
    assert(lane == 64 && ptr == progress+id && value == U(epoch));
    assert(barriers == 1 && !published);
    published = true;
}

U observe(U* ptr) {
    int other = int(ptr-progress);
    assert(lane < 40 && other >= 0 && other < 40 && other != id);
    assert(barriers == 1 && !((mask >> other) & 1));
    mask |= uint64_t(1) << other;
    // Alternate between an immediately ready flag and a newer publication.
    return U(epoch + (other & 1));
}

int main() {
    for (epoch=0; epoch<142; ++epoch) {
        for (id=0; id<40; ++id) {
            mask = 0;
            published = false;
            for (lane=0; lane<1024; ++lane) {
                barriers = 0;
                BODY
                assert(barriers == (epoch ? 2 : 0));
            }
            uint64_t result = mask | (uint64_t(published) << 40);
            assert(std::fwrite(&result, sizeof(result), 1, stdout) == 1);
        }
    }
}
"""
    source = _replace(source, "PACKED", initializer(initializer(row) for row in blocks))
    source = _replace(source, "BODY", HANDOFF)
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/"peer"
        run(["/usr/bin/clang++", "-std=c++17", "-O1", "-fsanitize=undefined",
             "-fno-sanitize-recover=all", "-x", "c++", "-", "-o", binary],
            input=source, text=True, check=True, timeout=30)
        trace = run([binary], stdout=PIPE, check=True, timeout=20).stdout
    expected = b"".join(pack("<Q", mask) for mask, _ in instruction_keys(waits))
    assert trace == expected
    print("Host handoff lane visits and trace SHA256", len(waits)*1024, sha256(trace).hexdigest())


def compile_virtual(data):
    src = data.copy()
    src["square.cu"] = '#include <cuda_runtime.h>\n'+INTRINSICS+FUNNEL+src["square.cu"]
    with TemporaryDirectory() as tmp:
        return profiles(Path(tmp), src)


def compare(name, radix, blocks):
    with redirect_stdout(None):
        reference = port_data(radix, False)
    changed = generate(reference, blocks)
    base, trial = compile_virtual(reference), compile_virtual(changed)
    assert len(base) == len(trial) == 7
    for key, (_, ops) in base.items():
        if "pipeline" not in key:
            assert ops == trial[key][1]
    for factor in (1, 3):
        token = f"pipelineILi{factor}E"
        (original, old), = [pair for key, pair in base.items() if token in key]
        (body, new), = [pair for key, pair in trial.items() if token in key]
        for op, n in (("barrier.sync 1, 512;", 2), ("barrier.sync 2, 512;", 1),
                      ("bar.warp.sync", 1), ("shfl.sync.bfly.b32", 16)):
            assert original.count(op) == body.count(op) == n
        for op in ("ld.global.b8", "st.global.b8", "ld.global.b16", "ld.shared.v4.b32",
                   "ld.shared.v2.b32", "ld.shared.b32", "st.shared.b32"):
            assert new[op] == old[op]
        assert body.count("ld.acquire.gpu.global.u32") == 1
        assert body.count("st.release.gpu.global.u32") == 1
        assert new["st.global.b32"] == old["st.global.b32"]+1
        assert new["bar.sync"] == 4 and old["bar.sync"] == 2
        print(name, factor, "PTX sites, delta, barriers, constant loads",
              old.total(), new.total(), new.total()-old.total(),
              new["bar.sync"], new["ld.const.b32"])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable prototype checks")
    with redirect_stdout(None):
        _, _, _, waits, blocks = plans()
    check_lanes(blocks, waits)
    for name in ("base", "low", "high"):
        compare(name, panels()[name], blocks)
