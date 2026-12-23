"""Replay the shared series for dyadic intervals of Proth window labels."""

from contextlib import redirect_stdout
from io import StringIO
from itertools import combinations
from math import isqrt
from time import process_time

from flint import ctx, nmod_poly

from proth_diffusion_bands import radix_rows, rank
from proth_diffusion_compose import apply
from proth_diffusion_core import shifts
from proth_diffusion_recode import selectors
from proth_diffusion_scalar import multiply, power, square, times
from proth_diffusion_wide import recover
from proth_diffusion_windows import codes, final_rows, index, transition
from proth_eta_paths import path_series, substitute


def square_jet(series, shift, width, precision):
    """Square a polynomial in w with binary Z-series coefficients, then multiply by Z^shift."""
    values = [0] * min(width, 2 * len(series) - 1)
    if shift < precision:
        mask = (1 << precision) - 1
        for i in range((len(values) + 1) // 2):
            values[2 * i] = (square(series[i]) << shift) & mask
    return values


def catalan(argument, width, precision):
    """Solve C = 1 + V C² by iteration in the Z-adic topology."""
    coeffs = [1]
    while True:
        squared = square_jet(coeffs, 0, width, precision)
        updated = times(argument, squared, precision, width - 1)
        updated[0] ^= 1
        if updated == coeffs:
            return coeffs
        coeffs = updated


def shared_series(width, precision):
    """The first width coefficients of H(Z,w), with H(Z,0) supplied just once."""
    base = path_series(precision)
    triangular = sum(
        1 << (i * (i + 1) // 2)
        for i in range(isqrt(2 * precision) + 1)
        if i * (i + 1) // 2 < precision
    )
    assert substitute(base, precision) == triangular
    product = [1]
    argument = [2, 2]  # Z(1+w)
    for level in range((width - 1).bit_length()):
        factor = catalan(argument, width, precision)
        product = times(product, factor, precision, width - 1)
        factor[0] ^= 1
        argument = square_jet(factor, 4 ** (level + 1), width, precision)
        if not any(argument):
            break
    scale = multiply(base, power(product[0], -1, precision), precision)
    return [multiply(v, scale, precision) for v in product] + [0] * (
        width - len(product)
    )


def adjacent_subsets(values):
    """Compute L(r) = XOR_{i subset r} values[r+i] from an input of length 2m-1."""
    if len(values) == 1:
        return values
    even = adjacent_subsets(values[:-1:2])
    odd = adjacent_subsets(
        [values[i] ^ values[i + 1] for i in range(1, len(values), 2)]
    )
    return [value for pair in zip(even, odd, strict=True) for value in pair]


def substitute_shifts(values, mask):
    """Homogenize R(y/(1+Zy²)) by multiplying through by (1+Zy²)^(width-1)."""
    if len(values) == 1:
        return values
    half = len(values) // 2
    low = substitute_shifts(values[:half], mask)
    high = substitute_shifts(values[half:], mask)
    result = low + [0] * len(values)
    for i, value in enumerate(high):
        result[half + i] ^= value
    for i, value in enumerate(low):
        result[len(values) + i] ^= (value << half) & mask
    return result


def reflected(width, precision):
    """Return E_(B-t)/T^(B-t) as a series in Z = T² for 1 <= t <= width."""
    assert width >= 2 and width & (width - 1) == 0
    jet = shared_series(width, precision)
    even = adjacent_subsets(jet[:-1])
    odd = adjacent_subsets(jet[1:])
    weighted = [value for pair in zip(even, odd, strict=True) for value in pair]
    return substitute_shifts(weighted, (1 << precision) - 1)[:width]


def direct(limit):
    """Compute the original Laurent columns from the path polynomials."""
    paths = radix_rows(limit)
    columns = [0] * (limit + 1)
    for u in range(1, limit + 1):
        row = paths(u)
        if row:
            for c in shifts(u):
                columns[c] ^= row
    paths.cache_clear()
    return columns


def check_boundary():
    maximum = 128
    count = bits = sharp = 0
    predicted = reflected(maximum // 2, 2 * maximum - 2)
    for width in (2, 4, 8, 16, 32):
        assert reflected(width, 2 * maximum - 2) == predicted[:width]
    literal = direct(5 * maximum)
    for block in (4, 8, 16, 32, 64, 128):
        for t in range(1, block // 2 + 1):
            c = block - t
            stop = 5 * block - t - 6
            delta = literal[c] ^ (square(predicted[t - 1]) << c)
            assert delta & ((1 << stop) - 1) == 0, (block, t)
            assert (delta >> stop) & 1 == int(t <= 3), (block, t, stop)
            count += 1
            bits += stop
            sharp += t <= 3
    print(
        "Reflected columns, coefficients below cutoff, sharp endpoints",
        count,
        bits,
        sharp,
    )


def base_coefficients(size):
    """Build H(Z,0) in characteristic two by increasing the precision at each Catalan step."""
    argument = nmod_poly([0, 1], 2)
    result = nmod_poly([1], 2)
    level = 0
    order = 1
    while order < size:
        factor = nmod_poly([1], 2)
        accurate = order
        while accurate < size:
            accurate = min(size, 2 * accurate + order)
            squared = factor.mul_low(factor, accurate)
            factor = 1 + argument.mul_low(squared, accurate)
        result = result.mul_low(factor, size)
        level += 1
        shift = 4**level
        order = 2 * order + shift
        if order < size:
            tail = factor + 1
            argument = tail.mul_low(tail, size - shift).left_shift(shift)
    return bytes(int(result[i]) for i in range(size))


def words(bits, zeros):
    """Fixed-width words with exactly the specified number of zero bits."""
    full = (1 << bits) - 1
    return [
        full - sum(1 << i for i in indexes)
        for indexes in combinations(range(bits), zeros)
    ]


def check_rank(rows, matrices, end):
    """Prove a rank lower bound for individual contributions with the actual mask."""
    heads = (14, 15, 16, 17, 19, 20, 22, 25, 27, 31, 32, 33, 35, 37)
    first = tuple(apply(row, matrices[1]) for row in rows)
    states = {(first, 0)}
    for _ in range(16):
        states = {
            (tuple(apply(row, matrix) for row in state), zeros + 1 - bit)
            for state, zeros in states
            for bit, matrix in enumerate(matrices)
        }
    for state, zeros in states:
        if zeros < 6:
            continue
        for row in state:
            packed = apply(row, end)
            assert all(((packed >> h) & 1) == (zeros == 6) for h in heads)

    size = ((heads[-1] + 1 - 8) << 16) + 1
    data = base_coefficients(size)
    assert sum(v << i for i, v in enumerate(data[:1024])) == path_series(1024)
    print("Prefix length", size)
    assert block_ranks(data, 16, heads[2:-2]) == [0, 10, 45, 120, 150, 60, 10]
    assert block_ranks(data, 8, heads) == [0, 9, 45, 120, 209, 84, 14]


def block_ranks(data, multiplier, heads):
    """Diagonal blocks at c = multiplier * K - 1 for K = 2^17."""
    ranks = []
    for zeros in range(7):
        lows = words(10, zeros)
        highs = words(6, 6 - zeros)
        block = []
        for head in heads:
            for high in highs:
                start = ((head - multiplier) << 16) + (high << 10) + 1
                block.append(sum(data[start + low] << i for i, low in enumerate(lows)))
        ranks.append(rank(block))
    print("B/K, ranks with six zeros, width bound", multiplier, ranks, sum(ranks))
    return ranks


def check_selection():
    """Apply both ways of making the columns to the recorded 147-band formula."""
    with redirect_stdout(StringIO()):
        bands, _ = recover()
        groups = selectors()
    rows = [sum(1 << index(*s) for s in group) for group in groups]
    matrices = [transition(bit) for bit in (0, 1)]
    end = final_rows(bands)
    for j in (3, 4, 5):
        k = 2 * j - 5
        scale = 1 << k
        codes_by_cost = codes(matrices, rows, end, k, 64)
        masks = [
            sum(1 << v for v, code in enumerate(codes_by_cost) if code >> i & 1)
            for i in range(8)
        ]
        last = max(mask.bit_length() - 1 for mask in masks)
        direct_start = process_time()
        literal = direct(last)
        direct_elapsed = process_time() - direct_start
        width = 32 * scale
        precision = (last - 8 * scale) // 2 + 1
        start = process_time()
        predicted = reflected(width, precision)
        elapsed = process_time() - start
        total = sum(
            (col & mask).bit_count() % 2 for col in literal[1:] for mask in masks
        )
        assert total == {3: 147, 4: 583, 5: 2429}[j]
        checks = hits = 0
        for block in (16 * scale, 32 * scale, 64 * scale):
            for t in range(1, block // 2 + 1):
                c = block - t
                if c > last:
                    continue
                assert last < 5 * block - t - 6 and c + 2 * precision > last
                estimate = square(predicted[t - 1]) << c
                assert (estimate ^ literal[c]) & ((1 << (last + 1)) - 1) == 0
                for mask in masks:
                    hit = (estimate & mask).bit_count() % 2
                    assert hit == (literal[c] & mask).bit_count() % 2
                    checks += 1
                    hits += hit
        assert hits == {3: 79, 4: 327, 5: 1399}[j]
        print(
            "Split, last cost, shared width, precision, checked bits, ones, total ones, shared and literal CPU ms",
            j,
            last,
            width,
            precision,
            checks,
            hits,
            total,
            round(1000 * elapsed, 3),
            round(1000 * direct_elapsed, 3),
        )
    check_rank(rows, matrices, end)


if __name__ == "__main__":
    ctx.threads = 1
    run_start = process_time()
    check_boundary()
    check_selection()
    print("CPU seconds", round(process_time() - run_start, 4))
