"""Replay grouped GFN seed powers with a six-product input square at high positions."""

from fractions import Fraction
from pathlib import Path
import re
from struct import pack
from subprocess import run
from tempfile import TemporaryDirectory

import numpy as np

from gfn_dither_columns_ptx import RUNTIME, kernel_bodies
import gfn_group_seeds as grouped


ROOT = Path(__file__).resolve().parent
LADDERS = r"""
#include <cuda_runtime.h>
__device__ __forceinline__ int __clzll(unsigned long long k) { return __builtin_clzll(k); }
#include "gfn_inverse_gate.cuh"
using namespace progression;

// Compare the 23-square inverse seed ladders after the initial CRT construction.
extern "C" __global__ void former(const W* positions, Digits* seeds) {
    const U i = blockIdx.x*blockDim.x+threadIdx.x;
    Position pos(positions[blockIdx.x]);
    Digits z = seeds[i];
    #pragma unroll 1
    for (U j=0; j<23; ++j) z = pos.multiply(z,z);
    seeds[i] = z;
}

extern "C" __global__ void revised(const W* positions, Digits* seeds) {
    const U i = blockIdx.x*blockDim.x+threadIdx.x;
    const Big q = (Big(positions[blockIdx.x]) << 24)+1;
    Digits z = seeds[i];
    #pragma unroll 1
    for (U j=0; j<23; ++j) z = inverse_gate::square(z,Digits(q),0);
    const Big value = z.value();
    seeds[i] = Digits(value >= q ? value-q : value);
}
"""


def bounds():
    upper = max(r+Fraction(2, 1621)+1/(r*1621**2)
                for r in (Fraction(1, 1 << 15), Fraction(1, 8)))
    assert upper < Fraction(127, 1000)
    squares = 254*20+2*17+135*23
    assert squares == 8219
    print("Wide seed squared over qR upper, removed canonicalizations",
          float(upper), squares-391)


def virtual(folder):
    (folder/"cuda_runtime.h").write_text(RUNTIME)
    programs = list(kernel_bodies(folder, LADDERS))
    assert [name for name, _, _ in programs] == ["former", "revised"]
    for name, body, ops in programs:
        label, = re.findall(r"(?m)^(\$L__BB\d+_\d+):\s*// =>This Inner Loop Header", body)
        loop = body.split(label+":", 1)[1].split(label+";", 1)[0]
        inner = re.findall(r"(?m)^\s*(?:@!?%p\d+\s+)?([a-z][\w.]+)\b", loop)
        assert "bra" in inner
        print("PTX static, loop and 23 passes", name, sum(ops.values()), len(inner),
              sum(ops.values())+22*len(inner))


def replay(folder):
    grouped.capacity_checks()
    plan, units, left, right = grouped.schedule()
    pilot, edges = grouped.controls(units)
    positions = [k for k in pilot+edges if k < 1 << 60]
    assert len(positions) == 48
    compiler = ["clang++", "-std=c++17", "-Wall", "-Wextra", "-Werror", "-O3",
                ROOT/"gfn_group_seeds.cpp"]
    audit, timer = folder/"verify", folder/"time"
    run([*compiler, "-fsanitize=undefined", "-fno-sanitize-recover=all", "-o", audit],
        check=True, timeout=25)
    for panel in (pilot, edges):
        data = plan+pack("<28Q", *panel)
        raw = run([audit, "--diagonal"], input=data, capture_output=True, check=True,
                  timeout=15).stdout
        digest = grouped.compare(raw, panel, left, right, panel is pilot)
        if panel is pilot:
            assert digest == grouped.DIGEST
    run([*compiler, "-o", timer], check=True, timeout=25)
    data = plan+pack("<48Q", *positions)
    raw = run([timer, "--time"], input=data, capture_output=True, check=True, timeout=15).stdout
    pairs = np.fromstring(raw.decode(), sep=" ").reshape(6, 2)
    assert (pairs > 0).all()
    wins = int((pairs[:, 1] < pairs[:, 0]).sum())
    totals = pairs.sum(axis=0)
    saving = 1-totals[1]/totals[0]
    by_order = [1-a[:, 1].sum()/a[:, 0].sum() for a in (pairs[::2], pairs[1::2])]
    print("Host seconds, former and revised", pairs.tolist())
    print("Totals, speedup, saving, wins, savings by order",
          totals.tolist(), totals[0]/totals[1], saving, wins, by_order)
    passed = saving > .05 and min(by_order) > 0 and wins >= 5
    print("Host timing gate", passed)
    if saving > 0:
        print("High screen share required at host ratio", 125.907976/(1894.998723792*saving))


if __name__ == "__main__":
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        bounds()
        virtual(folder)
        replay(folder)
