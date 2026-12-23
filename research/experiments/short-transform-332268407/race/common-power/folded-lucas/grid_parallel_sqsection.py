"""Finite inverse-theta contraction for every parity layer on square-lift masks."""
from itertools import combinations
from math import isqrt
from statistics import median
from time import process_time

from flint import ctx, nmod_poly

from grid_parallel_squarelift import circles, lift, reference
from grid_run_inverse import inverse_ratio
from proth_eta_window import insert_row, rational_degree

X = nmod_poly([0, 1], 2)


def euler(limit, stride):
    coefficients = [0]*limit
    radius = isqrt(limit)+1
    for n in range(-radius, radius+1):
        degree = stride*n*(3*n-1)//2
        if degree < limit:
            coefficients[degree] = 1
    return nmod_poly(coefficients, 2)


def coordinate(limit):
    """Return z(x), E_1(z(x)), F(x) using z x'(z)/x(z)=1+x(z)."""
    e1 = euler(limit, 1)
    e3 = euler(limit, 3)
    unit = e3.pow_trunc(9, limit).mul_low(e1.pow_trunc(3, limit).inverse_series_trunc(limit), limit)
    inverse = X
    precision = 2
    while precision < limit:
        precision = min(precision*2, limit)
        value = unit.truncate(precision).compose_mod(inverse, X**precision)
        argument = inverse.mul_low(value, precision)
        derivative = value.mul_low(1+argument, precision)
        inverse += (X+argument).mul_low(derivative.inverse_series_trunc(precision), precision)
    modulus = X**limit
    assert inverse.mul_low(unit.compose_mod(inverse, modulus), limit) == X
    eta = e1.compose_mod(inverse, modulus)
    f = eta.mul_low((1+X).inverse_series_trunc(limit), limit)
    return inverse, eta, f


def weights(f, h, length):
    c = (-h) % 8
    return (1+X).pow_trunc((7*h-c)//8, length).mul_low(f.pow_trunc(h, length), length)


def pooled(f, z, targets):
    h = max(targets)
    length = 1+h//24
    mask = [0]*length
    expected = nmod_poly([], 2)
    for current in targets:
        gap, rem = divmod(h-current, 24)
        assert not rem
        mask[gap] ^= 1
        expected += weights(f, current, length-gap).left_shift(gap)
    # One composition for the entire support followed by one weight product.
    combined = nmod_poly(mask, 2).compose_mod(z.truncate(length), X**length)
    result = weights(f, h, length).mul_low(combined, length)
    assert result == expected
    return result


def readout(inputs, targets, weights):
    h = max(targets)
    c = (-h) % 8
    offsets = [3*b for b in range(8) if b & c == b]
    value = 0
    for i in range(h//24+1):
        if weights[i]:
            for delta in offsets:
                t = h-24*i-delta
                if t > 0:
                    value ^= inputs[t]
    return value


def layer_inputs(r, hmax):
    """Construct the inverse samples from the original binary circle layers."""
    length = 1+(r*hmax-16)//24
    z, eta, f = coordinate(length)
    unit = (1+X).mul_low(eta.pow_trunc(16, length).inverse_series_trunc(length), length)
    bits = circles(length)
    _, independent = reference(length)
    outputs = {}
    for k in (2, 4, 8, 16):
        if k != 2:
            bits = lift(bits, k//2)
        assert (bits == independent[k]).all()
        raw = nmod_poly(bits.tolist(), 2)
        series = raw.compose_mod(z, X**length).mul_low(unit, length)
        if k == 2:
            assert series == f
        samples = {t: int(series[(r*t-16)//24]) for t in range(1, hmax+1, 3)}
        outputs[k] = samples
    return f, z, outputs, independent


def read_checks():
    singles = masks = changes = 0
    start = process_time()
    for r, hmax in ((16, 2551), (64, 931)):
        f, z, inputs, direct = layer_inputs(r, hmax)
        for h in range(1, hmax+1, 6):
            index = (r*h-16)//24
            coefficients = weights(f, h, 1+h//24)
            for k in inputs:
                value = readout(inputs[k], [h], coefficients)
                assert value == direct[k][index]
                singles += 1
            changes += int(direct[2][index] != direct[4][index])
        if r == 16:
            index = (r*2551-16)//24
            assert 1+r*2551 == 17*7**4
            assert direct[4][index] == 1 and direct[8][index] == 0
        for scale in (1, 7, 13, 19):
            labels = [scale*j*j for j in (1, 5, 7)]
            for size in (2, 3):
                for targets in combinations(labels, size):
                    coefficients = pooled(f, z, targets)
                    for k in inputs:
                        value = readout(inputs[k], targets, coefficients)
                        assert value == sum(int(direct[k][(r*h-16)//24]) for h in targets) % 2
                        masks += 1
    print("Individual and pooled parity checks, raw-to-four changes, CPU",
          singles, masks, changes, round(process_time()-start, 4))


def time_inverse():
    """Compare only the retained raw inverse coefficients of the two algorithms."""
    for cutoff in (1920, 3840, 7680):
        direct_times, compressed_times = [], []
        for _ in range(3):
            start = process_time()
            old = inverse_ratio(cutoff+1)
            retained = [int(old[i]) for i in range(0, cutoff+1, 24)]
            middle = process_time()
            _, _, f = coordinate(cutoff//24+1)
            current = [int(f[i]) for i in range(cutoff//24+1)]
            end = process_time()
            assert retained == current
            direct_times.append(middle-start)
            compressed_times.append(end-middle)
        old_cpu = median(direct_times)
        new_cpu = median(compressed_times)
        print("Inverse cutoff, old and compressed CPU, ratio", cutoff,
              round(old_cpu, 6), round(new_cpu, 6), round(old_cpu/new_cpu, 1))


def rank_checks():
    length = 4096
    _, _, f = coordinate(length)
    for scale in (19, 25, 31, 37):
        top = scale*73**2
        assert (top-scale*7**2)//24 >= length
        series = weights(f, top, length)
        bits = [int(series[i]) for i in range(length)]
        sequence = sum(bit << (i+1) for i, bit in enumerate(bits))
        order, _, _ = rational_degree(sequence, length)
        assert 4*order+2 >= length
        for b in (32, 64):
            assert b**3//96+b//8 < length
            width = b//8
            pivots = {}
            for row in range(width):
                packed = sum(bit << i for i, bit in enumerate(bits[row::width]))
                insert_row(pivots, packed)
            assert len(pivots) == width
        print("Top H, class, recurrence order, rank at modulus 64",
              top, top % 24, order, len(pivots))


def full_bounds():
    scale = 140_000_000+6_052_406-1
    assert 4*2*289 > 5*384 and 24*49 > 384
    length_log = scale+4
    assert length_log == 146_052_409 and 49**2 > 24*16+21
    b_log = 48_684_139
    assert 3*b_log == length_log+8 and b_log-3 < length_log-3
    # Pole order 7B²/16+B²/16+8B <= 5B²/8 for B>=64.
    assert 7*64**2//16+64**2//16+8*64 <= 5*64**2//8
    assert 5*256*8 < 7*64*24
    print("Log2 prefix, recurrence-order floor, split-rank floor",
          length_log, length_log-2, b_log-3)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    full_bounds()
    read_checks()
    time_inverse()
    rank_checks()
