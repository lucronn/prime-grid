"""Compile the fourth-power gate and compare every returned t with integer arithmetic."""

from hashlib import sha256
from pathlib import Path
from struct import pack
from subprocess import run
from tempfile import TemporaryDirectory

from gmpy2 import powmod

from gfn_discovery_fingerprint_host import PRIMARY, configuration, manifest, windows
from gfn_discovery_grid_preflight import SERIAL
from gfn_family_square_host import WIDTH, passing
from gfn_five_sources import _replace
from gfn_fourth_codegen import audit


HEADER = Path(__file__).with_suffix(".cuh")
FIRST, LAST = 1 << 16, 1 << 61
TRANSITIONS = (1 << 46, 1 << 60)
PASS_DIGEST = "940cbcb64faa3fb5d5d536d95c2d77dd919a899d2fd4478e2732327b4763b09a"

DEVICE = r"""
struct uint4 { unsigned x,y,z,w; };
inline uint4 make_uint4(unsigned a,unsigned b,unsigned c,unsigned d) { return {a,b,c,d}; }
__device__ __forceinline__ unsigned atomicAdd(unsigned* p,unsigned n) {
    return __atomic_fetch_add(p,n,__ATOMIC_RELAXED);
}
__device__ __forceinline__ int __popc(unsigned x) { return __builtin_popcount(x); }
__device__ __forceinline__ int __ffs(unsigned x) { return x ? 1+__builtin_ctz(x) : 0; }
"""


def serial_prefix():
    return SERIAL + r"""
unsigned atomicAdd(unsigned* p,unsigned n) { const auto before=*p; *p+=n; return before; }
int __popc(unsigned x) { return __builtin_popcount(x); }
int __ffs(unsigned x) { return x ? 1+__builtin_ctz(x) : 0; }
#define FOUR_GATE_SERIAL
"""


def gate_header(data):
    """Keep all mask and arithmetic helpers, omitting the incumbent kernel entry."""
    body = data["gfn_progression_gate.cuh"].split("__global__ void gate", 1)[0]
    return _replace(body, "#include <cuda_runtime.h>", "") + "} // namespace progression\n"


DRIVER = r"""
#include "gfn_family_four_gate.cuh"
#include <algorithm>
#include <iostream>
using progression::U;
using progression::W;

int main() {
    const W low = W(1)<<16, high = W(1)<<61;
    const U width = four_gate::width;
    const auto invalid = [](W first,U blocks) {
        try {
            four_gate::require_range(first,blocks);
        } catch (const std::runtime_error&) { return true; }
        return false;
    };
    if (!invalid(low,0) || !invalid(low-1,1) || !invalid(high-width+1,1)
            || !invalid(low,UINT32_MAX/width+1) || !invalid(UINT64_MAX,1)) return 2;
    for (W t : {W(1)<<46,W(1)<<60}) {
        for (W j=t-128; j<t+128; ++j)
            std::cout << j << ' ' << four_gate::passes(j) << '\n';
    }

    auto rows = four_gate::mask_rows();
    W first;
    U blocks, capacity, damage;
    while (std::cin >> first >> blocks >> capacity >> damage) {
        four_gate::require_range(first,blocks);
        auto supplied = rows;
        if (damage) {
            for (auto& row : supplied)
                if (row.x==3) row.z += 1;
        }
        std::vector<U> counts(blocks);
        std::vector<W> positions(capacity+1,UINT64_MAX);
        U used = 0;
        for (blockIdx.x=0; blockIdx.x<blocks; ++blockIdx.x)
            four_gate::gate(supplied.data(),U(supplied.size()),first,
                            counts.data(),&used,positions.data(),capacity);
        if (positions[capacity]!=UINT64_MAX || used>width*blocks) return 3;
        for (auto n : counts) std::cout << n << ' ';
        std::cout << used;
        for (U i=0; i<std::min(used,capacity); ++i) std::cout << ' ' << positions[i];
        std::cout << '\n';
    }
    return std::cin.eof() ? 0 : 4;
}
"""


def prepare(folder, data):
    for name in ("gfn_progression.cuh", "gfn_inverse_gate.cuh"):
        (folder/name).write_text(data[name])
    (folder/"gfn_progression_gate.cuh").write_text(gate_header(data))
    (folder/HEADER.name).write_text(HEADER.read_text())
    (folder/"device.cu").write_text(DEVICE + '#include "gfn_family_four_gate.cuh"\n')
    records = audit(folder, "device.cu")
    gate, = records.values()
    assert gate["max_threads"] == 256 and gate["min_blocks"] == 2
    assert gate["barriers"] == 3 and gate["shared"] == 17412
    assert not gate["local"] and not any("local." in op for op in gate["ops"])
    (folder/"serial.cpp").write_text(serial_prefix()+DRIVER)
    binary = folder/"replay"
    run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "serial.cpp", "-o", binary],
        cwd=folder, check=True, timeout=30)
    return binary


def panels():
    warm = 1 << 20
    fixed = [FIRST, warm, LAST-WIDTH]
    # Include two contiguous blocks at each transition and straddle each
    # threshold inside one block to test the per-position path choice.
    starts = [(t, 1) for t in fixed]
    for t in TRANSITIONS:
        starts.extend([(t-WIDTH, 2), (t-WIDTH//2, 1)])
    for panel in (4, 5):
        starts.extend((t, 1) for _, t, _ in windows(panel))
    return starts


def verify(binary):
    cases = [(t, blocks, WIDTH*blocks, 0) for t, blocks in panels()]
    warm = 1 << 20
    cases.extend([(warm, 1, 3, 0), (warm, 1, 0, 0), (warm, 1, WIDTH, 1)])
    inputs = "".join(f"{t} {blocks} {capacity} {damage}\n" for t, blocks, capacity, damage in cases)
    result = run([binary], input=inputs, capture_output=True, text=True, timeout=30)
    if result.returncode or result.stderr:
        raise RuntimeError(f"Gate replay failed with exit {result.returncode}: {result.stderr}")
    lines = iter(result.stdout.splitlines())
    for center in TRANSITIONS:
        for t in range(center-128, center+128):
            direct = powmod(2, t << 23, 1+(t<<24)) == 1
            assert next(lines).split() == [str(t), str(int(direct))]
    digest = sha256()
    masked = kept = tested = 0
    for first, blocks, capacity, damage in cases:
        expected = [passing(first+i*WIDTH, 24) for i in range(blocks)]
        counts = [n for n, _ in expected]
        passes = [t for _, group in expected for t in group]
        values = list(map(int, next(lines).split()))
        used, output = values[blocks], values[blocks+1:]
        if damage:
            assert sorted(output) != passes
            continue
        assert values[:blocks] == counts and used == len(passes)
        if capacity < blocks*WIDTH:
            assert used > capacity and output == passes[:capacity]
            continue
        assert sorted(output) == passes
        tested += blocks
        masked += sum(counts)
        kept += used
        for t in passes:
            digest.update(pack("<Q", t))
    assert next(lines, None) is None
    assert (tested, masked, kept) == (41, 42_023, 12_956)
    assert digest.hexdigest() == PASS_DIGEST
    print("Blocks, mask survivors, passes and ordered t digest", tested, masked, kept,
          digest.hexdigest())
    print("512 boundary powers, 5 range controls, two capacity controls and changed mask checked")


def main():
    data = configuration(0).payload()
    assert manifest(data) == PRIMARY
    with TemporaryDirectory() as tmp:
        verify(prepare(Path(tmp), data))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    main()
