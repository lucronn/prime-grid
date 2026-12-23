"""Independent checks on the paired mask, model and direct-test cost."""

import resource
from hashlib import sha256
from math import comb, factorial
from pathlib import Path

import numpy as np
from flint import arb, ctx, fmpz

D = 3**14
PIVOT = 15_884_389_367
MEDIAN = 2_977_921
TOTAL = 3_566_711
MASK = Path(__file__).with_name("grid_parallel_pelldiskmiddenserectsignsample.bits")


def products():
    small = [p for p in range(3, 193, 2) if fmpz(p).is_prime()]

    def smooth(k):
        for p in small:
            while k % p == 0:
                k //= p
        return k == 1

    cols = [c for c in range(35_001, 50_000, 2) if smooth(c)]
    rows = sorted(
        a * b
        for a in range(193, 617, 2)
        if fmpz(a).is_prime()
        for b in range(a + 2, 380_000 // a + 1, 2)
        if a * b >= 270_760 and fmpz(b).is_prime()
    )
    assert (len(cols), len(rows)) == (1451, 2819)
    raw = MASK.read_bytes()
    assert sha256(raw).hexdigest() == (
        "bf54372b5bc343ce1d2104173a273d5653163abcf1e1f3b9bf182e833a33ca0e"
    )
    size = 2 * len(rows) * len(cols)
    bits = np.unpackbits(np.frombuffer(raw, np.uint8), bitorder="little")
    assert len(bits) == size + 6 and not bits[size:].any()
    counts = bits[:size].reshape(-1, 2).sum(axis=1, dtype=np.int64)
    assert np.bincount(counts).tolist() == [1_255_841, 2_102_345, 732_183]
    labels = np.repeat(np.multiply.outer(rows, cols).ravel(), counts)
    assert len(labels) == TOTAL and size - len(labels) == 4_614_027
    assert np.count_nonzero(labels < PIVOT) == MEDIAN - 1
    assert np.count_nonzero(labels == PIVOT) == 1
    print("Survivors, both signs, pivot", len(labels), int((counts == 2).sum()), PIVOT)
    return labels


def dependence():
    k = (2**44 - 1) // (6 * D)
    assert k == 613_014
    assert 13**4 * 35 > 11**4 * 50 and 15**4 > 50_000
    max_rate = arb(236) / 10**9
    intensity = TOTAL * max_rate
    error = intensity**16 / factorial(16)
    for m in range(2, 17):
        ratio = arb(comb(m, 2)) / (3 * k - m)
        exceptional = (2**m - 1 - m) * 2902
        error += intensity**m / factorial(m) * exceptional / TOTAL * (ratio.exp() - 1)
    print("Uniform dependence error", error)
    assert error < arb("2.1e-9")
    return error


def hazard(v, scale):
    return -(1 - scale / (3 * arb(v)).log()).log()


def binned(values, scale):
    # Counts and sums are exact. Even the sum of the whole array fits in int64.
    lower = int(values.min())
    width = 2_000_000
    bins = (values - lower) // width
    counts = np.bincount(bins)
    sums = np.zeros(len(counts), dtype=np.int64)
    np.add.at(sums, bins, values)
    log_min = arb(3 * lower).log()
    curvature = (
        scale
        / (log_min * (log_min - scale))
        * (1 + 1 / log_min + 1 / (log_min - scale))
    )
    assert curvature < arb("1.1e-8")
    err = len(values) * curvature * width**2 / (2 * lower**2)
    total = arb(0)
    for count, value in zip(counts.tolist(), sums.tolist(), strict=True):
        if count:
            total += count * hazard(arb(value) / count, scale)
    return total, err


def forecast(values):
    scale = arb.const_euler().exp() * 44 * arb(2).log() / (2 * D)
    assert scale / arb(3 * int(values.min())).log() < arb(236) / 10**9
    uncertainty = dependence()
    before, remainder = binned(values[values < PIVOT], scale)
    after = before + hazard(PIVOT, scale)
    upper = 1 - (-(before + remainder)).exp() + uncertainty
    lower = 1 - (-after).exp() - uncertainty
    print("Taylor error and pivot bounds", remainder, upper, lower)
    assert upper < arb("0.49999994") and lower > arb("0.50000004")
    for weight, percent in [(arb(1), "56.342317"), (arb(4) / 5, "48.471376")]:
        estimate, err = binned(values, weight * scale)
        small = 1 - (-estimate).exp() - uncertainty
        large = 1 - (-(estimate + err)).exp() + uncertainty
        print("Whole grid, percent", 100 * small, 100 * large)
        assert arb(percent) - arb("0.000001") < 100 * small
        assert 100 * large < arb(percent) + arb("0.000001")


def direct_cost():
    # N-1 exceeds the lower decimal endpoint. Each binary power needs
    # floor(log2((N-1)/P)) squarings, with P < 2^28.
    assert 3 * 380_000 * 191 < 2**28
    bits = int((100_001_290 * arb(10).log() / arb(2).log()).floor().unique_fmpz())
    steps = bits - 28
    traffic = MEDIAN * steps * bits
    years = traffic / (8 * 320 * 10**9 * 31_557_600)
    print("Minimum bits, squarings, T4-years writing one residue", bits, steps, years)
    print("Seconds per full test", 31_557_600 / MEDIAN)


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (8, 9))
    ctx.prec = 144
    forecast(products())
    direct_cost()
