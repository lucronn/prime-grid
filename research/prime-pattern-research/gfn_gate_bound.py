"""Deterministic warp cost bounds in each complete high band, including the last clip."""

from fractions import Fraction
from math import comb, prod

from flint import arb, ctx
import numpy as np

from gfn_strided_mask import WIDTH, PRIMES, STEP, STOP


WHEEL = 255255
RESIDUES = 92160


def density_bounds():
    """Lower bound over full bands and upper bound per fixed 31-bit suffix."""
    primes = [p for p in PRIMES if WHEEL % p]
    assert len(primes) == 1021
    c = [arb(1), arb(0), arb(0), arb(0)]
    for p in primes:
        for i in range(3, 0, -1):
            c[i] -= c[i-1]/p
    probability = RESIDUES*sum(c)/WHEEL
    error = 64*sum(comb(len(primes), j) for j in range(4))
    upper = RESIDUES*sum(c[:3])/WHEEL
    rounding = 64*sum(comb(len(primes), j) for j in range(3))
    cap = int((upper*(1 << 31)+rounding).floor().unique_fmpz())
    assert probability > arb(".1099")
    print("Density, absolute error and per-prefix cap", probability.str(18), error, cap)
    return probability, error, cap


def prefix_histogram(free, cap):
    """Fill each prefix with the lightest allowable distinct 31-bit suffixes."""
    histogram = [0]*(free+1)
    for weight in range(32):
        mass = min(cap, comb(31, weight))
        for high in range(free-31+1):
            histogram[weight+high] += mass*comb(free-31, high)
        cap -= mass
        if cap == 0:
            return histogram
    raise ValueError("cap exceeds prefix population")


def minimum_weight(histogram, count):
    """Take the lightest count distinct suffixes, including a partial tied class."""
    total = 0
    for j, available in enumerate(histogram):
        mass = min(count, available)
        total += j*mass
        count -= mass
        if count == 0:
            return total, j
    raise ValueError("more suffixes than positions")


def deficit():
    """Bound proximity to a warp's combined bit mask using the wheel alone."""
    residues = np.arange(WHEEL, dtype=np.int64)
    clean = np.gcd(1+STEP*residues, WHEEL) == 1
    assert clean.sum() == RESIDUES
    # Charge two missing bits except at the OR itself and its 13 immediate children.
    allowance = 2*clean.astype(np.int16)
    for bit in range(13):
        allowance += np.roll(clean, 1 << bit)
    maximum = int(allowance.max())
    print("Wheel deficit allowance", maximum)
    assert maximum <= 13
    return maximum


def bounds():
    probability, error, cap = density_bounds()
    penalty = deficit()
    results = []
    total_before = total_after = 0
    increments = []
    for j in range(48, 60):
        length = min(1 << j, STOP-(1 << j))
        free = length.bit_length()-1
        assert length == 1 << free
        minimum = int((probability*length-error).ceil().unique_fmpz())
        weight, cutoff = minimum_weight(prefix_histogram(free, cap), minimum)
        full, _ = minimum_weight([comb(free, j) for j in range(free+1)], minimum)
        assert weight >= full
        span = WHEEL*WIDTH
        blocks = RESIDUES*((length+span-1)//span)
        old = (19+j)*minimum+weight
        new = (18+j)*(minimum+31*blocks)
        coarse = 1-Fraction(new, (19+j)*minimum+full)
        lower = 32*old+(64-penalty)*minimum
        refined = 1-Fraction(32*new, lower)
        assert refined > coarse > Fraction(15, 100)
        results.append((coarse, refined))
        total_before += lower
        total_after += 32*new
        increments.append(Fraction(32*(18+j), 32*(19+j+cutoff)+64-penalty))
        print("Band, guaranteed survivors, suffix floor, cut, blocks, savings",
              j+25, minimum, weight, cutoff, blocks, float(coarse), float(refined))
    print("Uniform savings", *[float(min(x)) for x in zip(*results)])
    ratio = Fraction(total_after, total_before)
    assert max(increments) < ratio
    print("Aggregate saving, largest incremental ratio", float(1-ratio), float(max(increments)))


def virtual_gate():
    """Inspect each gate as its own kernel before the full GPU scheduling question."""
    from pathlib import Path
    import re
    from tempfile import TemporaryDirectory

    from gfn_dither_columns_ptx import RUNTIME, kernel_bodies
    from gfn_inverse_gate import reference

    source = r"""
#include <cuda_runtime.h>
__device__ __forceinline__ int __clzll(unsigned long long k) { return __builtin_clzll(k); }
#include "gfn_inverse_gate.cuh"
using namespace progression;
__device__ __forceinline__ """ +reference()+r"""
extern "C" __global__ void former(const W* data,U* out) {
    U ix = blockIdx.x*blockDim.x+threadIdx.x;
    out[ix] = reference_euler(data[ix]);
}
extern "C" __global__ void revised(const W* data,U* out) {
    U ix = blockIdx.x*blockDim.x+threadIdx.x;
    out[ix] = inverse_gate::passes(data[ix]);
}
"""
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        (root/"cuda_runtime.h").write_text(RUNTIME)
        programs = list(kernel_bodies(root, source))
    assert [name for name, _, _ in programs] == ["former", "revised"]
    for name, body, ops in programs:
        # Split immediately after every branch, including fall-through paths.
        instructions = re.findall(r"(?m)^\s*(?:@!?%p\d+\s+)?([a-z][\w.]+)\b", body)
        lengths, count = [], 0
        for op in instructions:
            count += 1
            if op in ("bra", "bra.uni", "ret"):
                lengths.append(count)
                count = 0
        assert count == 0 and sum(lengths) == sum(ops.values())
        print("SM75 PTX, instruction total and branch-delimited counts", name, sum(lengths), lengths)


def sensitivity():
    """Maximize the saved share over allowed bit lengths and nonleading bits."""
    masked, joins = 40_731_239, 11_510_749
    calls = joins*21_746
    screen = Fraction("1894.998723792")
    full = Fraction(125_907_976, 1000)
    # This particular receipt uses widths up to 86, including unpriced audit bands.
    for bits in (60, 62):
        old = masked*(19+2*(bits-1))
        saved = masked*bits
        fraction = Fraction(saved, calls+old)
        years = screen*fraction
        print("Receipt mix at b, ratio, saving in years, campaign fraction",
              bits, float(fraction), float(years), float(years/full))
        assert years/full < Fraction(1, 5000)


if __name__ == "__main__":
    ctx.prec = 256
    bounds()
    sensitivity()
    virtual_gate()
