"""Prime bits by a smoothed explicit formula and two geometric progressions."""

from math import factorial
from time import process_time

from flint import acb, acb_series, arb, ctx, fmpz

from grid_parallel_pelldiskmiddenserectangle import SIDE, A, B


def bounds():
    ln2 = arb(2).log()
    ln3 = arb(3).log()
    m = 2**28
    scale = 2**27
    first = A * ln2 + B * ln3
    last = first + 4 * (SIDE - 1) * (ln2 + ln3)
    assert first > 332_192_812 * ln2
    assert last + 1 < 332_277_508 * ln2
    assert last + 1 < arb("1.72") * scale
    # Gamma bound for 3 + 4 cos(x) + cos(2x) at height 2^2048.
    assert 5 + 16 + 4 * 2049 * ln2 < 5710
    gap = arb(4) / (3 * 12000 + 5710) - arb(1) / 12000
    assert gap > arb(1) / 80000
    assert 5 * (5 + 2049 * ln2 / 2) < 3600
    assert 3600 * (2**2048 + 1) < 2**2061
    assert 332_192_812 > 4152 * 80000
    assert 2061 + 1 - 4152 < -2089
    print("Max log(n)/scale, zero-free gap", (last + 1) / scale, gap)
    # Full extraction, including one bit per label.
    height_bits = 332_277_539
    norm_bits = 332_277_508
    assert 2 * m == 2**29
    assert 29 + norm_bits + 2 == height_bits
    # T/(T-1) raised to m is below two. 13(log T+2)/m < 16.
    assert m < 2**40 and height_bits > 43
    assert 13 * (height_bits * ln2 + 2) / m < 16
    raw_tail = norm_bits - 2 * m + 8
    assert raw_tail + SIDE**2 < -137_000_000
    # The negative even zeros also fit under the packed error allowance.
    assert 3 * 332_192_812 - 5 > SIDE**2 + 137_000_000
    print("Individual and packed tail log2 upper bounds", raw_tail, raw_tail + SIDE**2)


def kernel(z, m):
    wide = z / 2
    narrow = z / (2 * m)
    return (wide.sinh() / wide) * (narrow.sinh() / narrow) ** m


def spectral(n, root, scale, m):
    logn = arb(n).log()
    h = logn / (scale * n)
    return ((root - 1) * logn).exp() * kernel(h * root, m) / scale


def geometric(z, base, side, factor):
    ratio = (z * arb(base).log()).exp() * factor
    return (1 - ratio**side) / (1 - ratio)


def shared(root, scale, m, side, packed):
    """Series in the shift by one and derivatives in the Mellin variable."""
    column = 2 if packed else 1
    row = 2**side if packed else 1
    ctx.cap = 17

    def one_box(power):
        return acb_series(
            [
                0 if k % 2 else arb(1) / (factorial(k + 1) * power**k)
                for k in range(ctx.cap)
            ]
        )

    coeffs = one_box(2) * one_box(2 * m) ** m
    total = acb(0)
    for r in range(0, ctx.cap, 2):
        z = acb_series([root - 1 - r, 1])
        binomial = acb_series([1])
        shifted = acb_series([0])
        for k in range(37):
            s = z - k
            term = (s * arb(12).log()).exp() * geometric(s, 16, side, column)
            shifted += binomial * term * geometric(s, 81, side, row)
            binomial = binomial * s / (k + 1)
        total += coeffs[r] * (root / scale) ** r * factorial(r) * shifted[r]
    return total / scale


def check_shared(root):
    for packed in (False, True):
        for side in (2, 5):
            captured = shared(root, 8, 4, side, packed)
            direct = sum(
                (2 ** (i + j * side) if packed else 1)
                * spectral(1 + 12 * 16**i * 81**j, root, 8, 4)
                for j in range(side)
                for i in range(side)
            )
            error = abs(direct - captured)
            print(
                "Geometric first zero, packed, side, absolute error",
                packed,
                side,
                error,
            )
            assert error < arb("1e-10")


def toy(roots):
    m = 4
    n = 13
    scale = 3
    height = 989
    h = arb(n).log() / (scale * n)
    assert h < arb(2) / (n + 2)
    assert arb(height).zeta_nzeros() == len(roots) and roots[-1].imag < height
    partial = spectral(n, arb(1), scale, m)
    partial -= 2 * sum(spectral(n, root, scale, m).real for root in roots)
    zeros = 13 * (arb(height - 1).log() + 1 + arb(1) / m) / (m * (height - 1) ** m)
    error = h.exp() * 2 * (2 * m) ** m * zeros / (scale * h ** (m + 1))
    ratio = (2 * h).exp() / (n * n)
    error += ratio / (scale * n * (1 - ratio))
    print("Certified single, sum and error", n, partial, error)
    assert partial - error > arb("0.5") and partial + error < arb("1.5")


def panel(roots):
    m, scale = 4, 8
    labels = [1 + 12 * 16**i * 81**j for j in range(2) for i in range(2)]
    truth = [int(fmpz(n).is_prime()) for n in labels]
    values = []
    for n in labels:
        assert arb(n).log() / (scale * n) < arb(2) / (n + 2)
        total = spectral(n, arb(1), scale, m)
        total -= sum(spectral(n, arb(-2 * k), scale, m) for k in range(1, 13))
        for index, root in enumerate(roots, 1):
            total -= 2 * spectral(n, root, scale, m).real
            if index in (32, 128, 640):
                print("Label, positive zeros, partial sum", n, index, total.str(10))
        values.append(total)
    assert all(abs(v - b) < arb("0.5") for v, b in zip(values, truth))
    for mask in range(16):
        error = sum(
            v - b for i, (v, b) in enumerate(zip(values, truth)) if mask >> i & 1
        )
        assert abs(error) < arb("0.5")
    weighted = sum(2**i * v for i, v in enumerate(values))
    bitmap = sum(2**i * b for i, b in enumerate(truth))
    print("Truth, measured 16 masks, weighted and exact", truth, weighted, bitmap)
    assert abs(weighted - bitmap) > arb("0.5")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 88
    ctx.threads = 1
    start = process_time()
    bounds()
    roots = acb.zeta_zeros(1, 640)
    print("Zero CPU seconds", process_time() - start)
    toy(roots)
    panel(roots)
    check_shared(roots[0])
    print("Replay CPU seconds", process_time() - start)
