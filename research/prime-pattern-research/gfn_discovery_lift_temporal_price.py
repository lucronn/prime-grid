"""Check CPU and virtual packet costs for the time-accumulated correction alarm."""

from fractions import Fraction as F
from pathlib import Path
import re
from tempfile import TemporaryDirectory

import numpy as np


from gfn_discovery_lift_alarm_price import FIELD, LANES, STEADY
from gfn_discovery_lift_priority import (
    UNIT, baseline, costs, price, priority, queue, retime, split_last, visits,
)
from gfn_dither_columns_ptx import RUNTIME, kernel_bodies

HEADER = "gfn_discovery_lift_temporal.cuh"


def virtual(folder, fused):
    (folder/"cuda_runtime.h").write_text(RUNTIME)
    source = f'#include "{HEADER}"\n'
    source += """template __global__ void q_front<0>(const int32_t* __restrict__,
            int32_t* __restrict__, int64_t* __restrict__, const int32_t* __restrict__,
            const q_column::Root* __restrict__, int32_t, int);\n"""
    for checks in range(3):
        for length in (8, 16, 32, 128):
            source += f"""template __global__ void time_sweep<{checks},{length}>(
                const temporal::Input* __restrict__, const temporal::Factors* __restrict__,
                const temporal::Weights* __restrict__, int32_t* __restrict__,
                int64_t* __restrict__, int32_t);\n"""
        if checks:
            for sibling in ("true", "false"):
                source += f"""template __global__ void time_merge<{checks},{sibling}>(
                    const int64_t* __restrict__, const temporal::Weights* __restrict__,
                    int32_t* __restrict__, int32_t);\n"""
    source += """
__global__ void constant_width(const int32_t* __restrict__ input, int32_t* __restrict__ out,
                              int64_t* __restrict__ sums, const int32_t* __restrict__ weights,
                              const q_column::Root* __restrict__ roots, int32_t q) {
    q_column::packet<2>(input,out,sums,weights,roots,q,2048,blockIdx.x,threadIdx.x);
}
"""
    flags = ["-DTEMPORAL_FUSED"] if fused else []
    front = {}
    sweep = {}
    merge = {}
    sectors = {}
    last = {}
    for name, body, ops in kernel_bodies(folder, source, *flags):
        stage = next((k for k in ("time_normalize", "time_decide", "time_vote") if k in name), None)
        if stage:
            last[stage] = sum(ops.values())
            traffic = {k: v for k, v in ops.items()
                       if k.startswith(("ld.global", "st.global", "shfl", "bra"))}
            print(stage, last[stage], traffic)
            continue
        assert not any(k.startswith(("bra", "bar", "shfl")) for k in ops)
        total = sum(ops.values())
        if "time_sweep" in name:
            checks, length = map(int, re.search(r"ILi(\d)ELi(\d+)EE", name).groups())
            assert ops["mad.wide.s32"] == body.count("mad.wide.s32")
            if fused:
                assert ops["mad.wide.s32"] >= checks*length
            if checks == 2:
                assert ops["ld.global.nc.v2.b32"] == length
            sweep[checks, length] = total
        elif "time_merge" in name:
            checks, sibling = map(int, re.search(r"ILi(\d)ELb(\d)EE", name).groups())
            merge[checks, sibling] = total
            # All weights are uniform within a warp. Partial inputs are 64-bit.
            sectors[checks, sibling] = sum(n for op, n in ops.items()
                                           if op.startswith("ld.global") and "b32" in op)
        else:
            key = next(k for k in ("constant_width", "time_front", "q_front") if k in name)
            front[key] = total

    print("Fused, controls, merge sites", fused, front, merge)
    slopes = {}
    for checks in range(3):
        a, b, c, d = (sweep[checks, n] for n in (8, 16, 32, 128))
        print("Checks, sweep sites at lengths 8, 16, 32, 128", checks, a, b, c, d)
        assert 12*(b-a) == 6*(c-b) == d-c
        slopes[checks] = (F(c-b, 16), 2*b-c)
    charges = [(s-slopes[0][0], k-slopes[0][1]) for s, k in slopes.values()]
    print("Slope and one-time differences", [(float(v), k) for v, k in charges])
    return front["time_front"]-front["q_front"], charges, merge, sectors, last


def ownership(trace):
    tiles = [tile for tile, _ in trace if tile is not None]
    assert tiles == list(range(128)) and len(trace) == 132
    group, warp, lane = np.indices((32, 16, 32), dtype=np.int32)
    row = group%8+32*(group//8)+8*(warp//4)+128*(lane//8)
    column = 8*(warp%4)+lane%8
    offset = 32*row+column
    assert np.array_equal(np.sort(offset.ravel()), np.arange(16384))
    # Each eight-lane group touches one aligned sector of emitted words and two of sums.
    assert np.all(offset[:, :, ::8] % 8 == 0)
    assert np.all(np.diff(offset.reshape(-1, 8), axis=1) == 1)
    assert np.all(row//128 == lane//8)
    used = np.zeros((512, 4096), dtype=bool)
    for tile in tiles:
        physical = row*4096+32*tile+column
        assert np.array_equal(physical//32, row*128+tile)
        assert np.array_equal(physical%32, column)
        used[row, 32*tile+column] = True
    assert used.all()
    print("Active tiles, words, b partials per root", len(tiles), used.size, offset.size)


def traffic(checks, sectors):
    # The merge weights count virtual broadcasts. Each 8-byte input has a store and read.
    first_weights = 32*(64*sectors[checks, 0]+256*sectors[checks, 1])
    first_pass = 16*(16384*checks+65536)
    second_pass = 4*32*320*checks
    # Per-carry warp: four 16-byte records once, then one weight vector per tile.
    factors = 512*2*32
    temporal = 65536*32
    sibling_weights = 16384*32
    before = F("31.4375")-3
    arrays = before+F(first_pass+factors+temporal+sibling_weights+first_weights, 2**20)
    low = arrays+F(2*second_pass, 2**20)
    high = arrays+F(9*second_pass, 2**20)
    # After reading the partials, normalization loads a root and writes three words
    # with one active lane. The decision reads two permuted 12-byte record streams,
    # one scalar and writes one error. One vote warp reports all discrepancies.
    last = (32*checks*(1+3+2*12+1+1)+4*checks+1)*32
    print("Checks, b MiB, partials MiB, net MiB ideal and strided with final stages",
          checks, 16*16384*checks/2**20, first_pass/2**20,
          *rounded(low+F(last, 2**20), high+F(last, 2**20)))


def rounded(*items):
    return tuple(round(float(x), 6) for x in items)


def margins(base, trace, forward, charges, merge, checks, final, spill=0):
    # Remove the one MAC already charged to the carry, replacing it with the sweep delta.
    slope, setup = charges[checks]
    gross, peak = price(visits(trace, forward, slope-1+spill), base)
    old_merge = F(1, 16)+F(2, 32)+(FIELD+128)/2048
    # One load of the four possible q records, then keep the selected values live.
    launch = F(setup+1, 128)
    stage = 64*merge[checks, 0]+256*merge[checks, 1]
    # Two separate launches of one warp per 32 offsets. Round each to 40 blocks.
    padded = 80*merge[checks, 0]+280*merge[checks, 1]
    branches = final["time_normalize"]+final["time_decide"]
    tail = checks*32*branches+final["time_vote"]
    padded_tail = ((checks*32+39)//40)*40*branches+40*final["time_vote"]
    gross += old_merge-launch-F(stage+tail, LANES)
    peak += old_merge-launch*F(5, 4)-F(padded+padded_tail, LANES)
    return gross, peak


def run():
    trace = split_last(priority(retime(queue(19))))
    base = costs(baseline())
    ownership(trace)
    with TemporaryDirectory() as tmp:
        for fused in (False, True):
            front, charges, merge, sectors, last = virtual(Path(tmp), fused)
            for checks in (1, 2):
                traffic(checks, sectors)
                room = margins(base, trace, front, charges, merge, checks, last)
                us = min(room)*UNIT/1000
                print("Checks, aggregate, peak, us and full replay % if positive",
                      checks, *rounded(*room, us, max(0, min(room))*LANES*100/STEADY))
                for penalty in (1, 2):
                    stressed = margins(base, trace, front, charges, merge, checks, last, penalty)
                    print("Added carry operations, aggregate, peak", penalty, *rounded(*stressed))
                if checks == 2:
                    assert min(stressed) < 0
                    print("After 1 extra microsecond, us", *rounded(us-1))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable layout and price checks")
    run()
