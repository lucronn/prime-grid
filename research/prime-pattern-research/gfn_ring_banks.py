"""Verify row-local edge slots and compare modeled warp transactions on the signed ring."""

from pathlib import Path
from tempfile import TemporaryDirectory

from gfn_dither_columns_ptx import kernel_bodies
from gfn_five_sources import _replace
from gfn_ring_indices import PITCH, ROWS, SIZE, TILES, WIDTH, reject
from gfn_ring_sustained_t4 import KERNEL, configuration
from gfn_warp_floor import EXTRA, RUNTIME, WARP


def revised(source):
    """Keep separate shared arrays, with two endpoints separated by one warp."""
    source = _replace(source, """// Positions 0..511 carry intra-warp values. Each row end goes into
// one of two additional banks, alternated after the grid barrier.""",
                      """// Within a 33-element row the two endpoints map to the same bank.
// One supplies the previous tile while the other takes the new edge.""")
    source = _replace(source, "entries = threads+2*warps", "entries = threads+warps")
    source = _replace(source, "sizeof(CarryStorage) == 32640", "sizeof(CarryStorage) == 31680")
    source = _replace(source, "threads+warps+lane/2", "33*(lane/2)")
    source = _replace(source, """    const int edge = threads+(t&1)*warps+warp;
    const int out = col == 31 ? edge : lane;
    const int prior = col == 0 ? (edge^warps) : lane-1;""", """    const int base = lane+warp;
    const int swap = (t&1)*32;
    const int out = base+1-(col==31 ? swap : 0);
    const int prior = base+(col==0 ? swap : 0);""")
    source = _replace(source, """    // All in-place reads by these 16 rows precede the final writes.
    __syncthreads();""", """    // Each row belongs to one warp, including its in-place input.
    __syncwarp(0xffffffffu);""")
    return _replace(source, "    save_z(a,out,z);\n    __syncthreads();",
                    "    save_z(a,out,z);\n    __syncwarp(0xffffffffu);")


def offsets(warp, tile, stride=33, invert=False):
    base = stride*warp
    shift = 32*((tile & 1) ^ int(invert))
    put = [base+i+1 for i in range(31)]+[base+32-shift]
    get = [base+shift]+put[:31]
    return put, get


def records(stride=33, invert=False, wrong_edge=False, bad_wrap=False, stale=False):
    """Advance at warp granularity, publishing all writes before dependent reads."""
    assert WIDTH == 32 and TILES == 128
    for block in range(0, ROWS, 16):
        slope, quotient = [None]*528, [None]*528
        # Odd lanes inspect the old even slots after the bootstrap warp barrier.
        # A write over an even slot is safe only for that slot's own reader.
        for lane in range(32):
            slope[lane] = ((block+lane//2)*PITCH-2+(lane%2))%SIZE+1
        for warp in range(16):
            target = stride*warp+int(wrong_edge)*2
            assert target >= 32 or target == 2*warp
            assert 0 <= target < len(slope)
            edge, prior = slope[2*warp+1], slope[2*warp]
            slope[target] = edge
            quotient[target] = (edge, prior)
        for tile in range(TILES):
            owners = set()
            for warp in range(16):
                put, get = offsets(warp, tile, stride, invert)
                used = set(put+get)
                assert len(used) == 33 and max(used) < len(slope)
                assert not owners.intersection(used)
                owners.update(used)
                first = (block+warp)*PITCH+tile*WIDTH
                for col, dst in enumerate(put):
                    slope[dst] = first+col+1
                for col, (dst, src) in enumerate(zip(put, get, strict=True)):
                    index = first+col
                    incoming = slope[src]
                    assert incoming is not None
                    if not index and not bad_wrap:
                        incoming = -incoming
                    assert incoming == (index or -SIZE)
                    quotient[dst] = (slope[dst], incoming)
                for col, src in enumerate(get):
                    index = first+col
                    if stale and not col and tile:
                        src = put[-1]
                    prev = (index-1)%SIZE
                    assert quotient[src] == (prev+1, prev or -SIZE)
            assert len(owners) == 528


def wavefronts(request, width):
    """Count distinct four-byte addresses per bank in each 128-byte subrequest."""
    group = 32//width
    total = 0
    for start in range(0, 32, group):
        banks = [set() for _ in range(32)]
        for pos in request[start:start+group]:
            for word in range(width*pos, width*(pos+1)):
                banks[word%32].add(word)
        total += max(map(len, banks))
    return total


def traffic():
    # Two consecutive tiles exhaust even and odd permutations.
    for name in ("original", "row"):
        counts = [0, 0]
        for tile in range(2):
            for warp in range(16):
                if name == "row":
                    requests = offsets(warp, tile)
                else:
                    edge = 512+16*tile+warp
                    interior = list(range(32*warp, 32*warp+31))
                    requests = (interior+[edge], [edge^16]+interior)
                for request in requests:
                    assert len(set(request)) == 32
                    for width in (1, 2):
                        waves = wavefronts(request, width)
                        if name == "row":
                            assert waves == width
                        counts[width-1] += waves
        factor = (ROWS//16)*(TILES//2)
        scalar, wide = counts
        print(name, "per plane per pair of tiles and block, 32/64-bit", scalar, wide,
              "regular wavefronts per boundary", (11*scalar+2*wide)*factor)


STUB = """#pragma once
#include <cuda_runtime.h>
namespace cooperative_groups {
struct grid_group { __device__ __forceinline__ void sync() const { __syncthreads(); } };
__device__ __forceinline__ grid_group this_grid() {return {};}
}
"""
UNIT = """#include <gfn_ring_kernel.cuh>
template __global__ void ring::pipeline<1>(unsigned*,unsigned*,const ring::Bank*,const uint16_t*);
template __global__ void ring::pipeline<3>(unsigned*,unsigned*,const ring::Bank*,const uint16_t*);
"""


def compiler(point, folder):
    trial = configuration(point)
    data = trial.payload()
    for name, text in data.items():
        (folder/name).write_text(text)
    (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA)
    (folder/"cooperative_groups.h").write_text(STUB)
    flags = [flag for flag in trial.build("g++-13", False) if flag.startswith("-D")]
    lengths = {}
    for label, source in (("original", data[KERNEL]), ("row", revised(data[KERNEL]))):
        (folder/KERNEL).write_text(source)
        for name, body, ops in kernel_bodies(folder, UNIT, *flags):
            if not name.startswith("_ZN4ring8pipelineILi"):
                continue
            mult = int(name.split("ILi")[1][0])
            n = sum(ops.values())
            shared = {k: v for k, v in ops.items() if ".shared." in k}
            print(point, label, mult, "instructions", n, "block/warp sync",
                  ops["bar.sync"], ops["bar.warp.sync"], "shared", shared)
            lengths[label, mult] = n
    return all(100*lengths["row", m] <= 101*lengths["original", m] for m in (1, 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic assertions")
    records()
    reject(records, stride=32)
    reject(records, invert=True)
    reject(records, wrong_edge=True)
    reject(records, stale=True)
    reject(records, bad_wrap=True)
    print("Position tags", SIZE, "damaged layouts rejected", 5)
    traffic()
    with TemporaryDirectory() as temp:
        outcomes = [compiler(point, Path(temp)) for point in ("four", "one")]
        print("Static size test", all(outcomes))
