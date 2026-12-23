"""True prefix data on an address rectangle, including the carry into the high part."""

from itertools import combinations
from math import isqrt
from random import Random
from time import process_time

import numpy as np
from flint import arb, ctx

from proth_diffusion_cartier import monomials
from proth_diffusion_pascalarc import parity
from proth_diffusion_pascalprefix import WIDTHS, prefix
from proth_diffusion_pascalshared import HEIGHT, LIMIT, SHARED_BITS, STEP_BITS, M


def inert_primes():
    """Segmented count in the class 3 mod 4, one byte per possible index."""
    end = 1 << 27
    base = np.ones(isqrt(end) + 1, dtype=np.bool_)
    base[:2] = False
    for n in range(2, isqrt(len(base)) + 1):
        if base[n]:
            base[n * n :: n] = False
    rules = [(int(p), pow(4, -1, int(p))) for p in np.flatnonzero(base) if p > 2]
    counts = [0] * 3
    for first in range(LIMIT + 3, end, 1 << 22):
        allowed = np.ones(1 << 20, dtype=np.bool_)
        for p, inv in rules:
            allowed[-first * inv % p :: p] = False
        counts[first.bit_length() - 25] += int(allowed.sum())
    assert counts == [492936, 947272, 1822615]
    print("Inert primes by octave and total", counts, sum(counts))
    return sum(counts)


def bounds(available):
    """Density, rectangle width, code length, shift loss and exceptional fraction."""
    lift = (HEIGHT + 4) // 2
    modulus = HEIGHT + 2 - lift
    assert (lift, modulus) == (86_530_002, 86_530_000)
    # Y = 3FU. R = sqrt(Y) lies strictly between the powers used below.
    assert 3 * arb("2.58") > 4 and 3 * arb("2.60") < 8 and M % 2 == 1
    lower_root = (M + 2) // 2
    upper_root = (M + 3) // 2
    assert 3 * 694922731 < (1 << 31)
    # 2^24197141 < 3W < 2^24197142, from the 30 leading bits.
    assert 3 * 694922730 > (1 << 30)
    t_min = lower_root - lift - 24_197_142
    t_max = upper_root - lift - 24_197_141
    assert 1 + 2 * t_min - modulus > 24_000_000
    assert t_max + 32 + 60 < modulus < 2**27
    assert 81 + (M + 27 - SHARED_BITS) // 2 - STEP_BITS + 1 == -3693
    hit = (
        1 / (arb(".033751") * (M + 27) * arb(2).log())
        - 8 * arb(".955") / (3 * 2**30)
        - arb(2) ** -999
    )
    assert hit > arb(2) ** -23
    print("Starting mark fraction floor, T exponents", hit, t_min, t_max)
    slope_bits = STEP_BITS - 10
    assert WIDTHS[0] == 1 << 22
    for split, k, lost_density, carry in (
        (67_467_833, 2_400_000, 23, 0),
        (79_566_405, 2_000_000, 24, 1),
    ):
        x_bits = split
        if carry:
            x_bits -= 24_197_142 + 1
            assert 2 * arb(2) ** -24_197_141 + 2 * arb(2) ** (-split) < arb(2) ** -24
        z_bits = STEP_BITS - 1 - split
        assert k <= available and k % 2 == 0
        assert 27 * k < min(x_bits, z_bits)
        rank = k - (k + 1).bit_length() - lost_density - 2
        assert rank > 66 and rank - 44 <= slope_bits
        opening = rank - 23 - carry
        exception = rank - 66
        print(
            "Cut, x and z width exponents, code length, rank exponents, exception saving",
            split,
            x_bits,
            z_bits,
            k,
            rank,
            opening,
            exception,
        )
        if carry:
            assert (rank, opening, exception) == (1999953, 1999929, 1999887)
        else:
            assert (rank, opening, exception) == (2399953, 2399930, 2399887)


def binary_rank(rows):
    pivots = {}
    for word in rows:
        while word:
            leading = word.bit_length() - 1
            if leading not in pivots:
                pivots[leading] = word
                break
            word ^= pivots[leading]
    return len(pivots)


def lift_at(residues, begin, width, rng):
    """Draw a uniform lift, constraining only the assigned coordinates."""
    value = 0
    modulus = 1
    for p, r in residues:
        value += modulus * ((r - value) * pow(modulus, -1, p * p) % (p * p))
        modulus *= p * p
    start = begin + (value - begin) % modulus
    assert width >= modulus
    return rng.randrange(start, begin + width, modulus)


def minor_checks():
    rng = Random(7519)
    # N = 17 + 8(x + 2^l z), including arbitrary cutoffs H for the square counts.
    off = diagonal = nonzero = full = 0
    for primes, split, z_length, tries in (
        ((3, 7), 6, 61, 80),
        ((3, 11), 7, 131, 60),
        ((3, 7, 11, 19), 16, 65536, 4),
    ):
        weight = len(primes) // 2
        words = list(combinations(primes, weight))
        for turn in range(tries):
            stride = 1 << split
            xx = {p: rng.randrange(p * p) for p in primes}
            zz = {
                p: ((p - 17 - 8 * xx[p]) * pow(8 * stride, -1, p * p)) % (p * p)
                for p in primes
            }
            xs = [lift_at([(p, xx[p]) for p in c], 0, stride, rng) for c in words]
            zs = [
                lift_at([(p, zz[p]) for p in primes if p not in c], 1, z_length, rng)
                for c in words
            ]
            rows = []
            for i, x in enumerate(xs):
                row = 0
                for j, z in enumerate(zs):
                    number = 17 + 8 * (x + stride * z)
                    separating = [p for p in words[i] if p not in words[j]]
                    assert all(number % (p * p) == p for p in separating)
                    if i != j:
                        assert separating
                        off += 1
                        assert parity(number, turn % 4 + 1) == 0
                        continue
                    row |= parity(number, turn % 4 + 1) << j
                    diagonal += 1
                rows.append(row)
            hits = sum(bool(word) for word in rows)
            assert binary_rank(rows) == hits
            nonzero += hits
            full += int(hits == len(words))
    assert full and nonzero
    print(
        "CRT off-diagonals, diagonals, marked, full minors",
        off,
        diagonal,
        nonzero,
        full,
    )


def interpolation(nodes):
    """Compute the cleared Lagrange identity over F_2[X] via shift/XOR."""
    pairs = list(combinations(range(len(nodes)), 2))

    def polynomial(skip):
        shift = (
            sum(v - nodes[skip] for v in nodes[skip + 1 :]) if skip is not None else 0
        )
        answer = 1 << shift
        for a, b in pairs:
            if skip not in (a, b):
                answer ^= answer << (nodes[b] - nodes[a])
        return answer

    delta = polynomial(None)
    weights = [polynomial(j) for j in range(len(nodes))]
    degree = sum(nodes[b] - nodes[a] for a, b in pairs)
    assert delta & 1 and delta.bit_length() == degree + 1
    assert all(w.bit_length() <= degree + 1 for w in weights)
    for i in range(len(nodes)):
        result = 0
        for v, w in zip(nodes, weights, strict=True):
            result ^= w << (i * v)
        assert result == (delta if i == 0 else 0)
    return delta, weights


def transformed(rows, poly, count):
    answer = [0] * count
    for d in monomials(poly):
        for i in range(count):
            answer[i] ^= rows[i + d]
    return answer


def shift_tests():
    rng = Random(881)
    identities = trials = equations = 0
    for n in range(2, 13):
        for _ in range(12):
            nodes = sorted(rng.sample(range(3 * n), n))
            delta, weights = interpolation(nodes)
            identities += n
            if n > 5:
                continue
            degree = delta.bit_length() - 1
            width = degree + 37
            # Independent fields indexed by i, to test the identity even without
            # any dependence between different translates of the original mark.
            fields = [
                [rng.getrandbits(width) for _ in range(width + i * nodes[-1])]
                for i in range(n)
            ]
            left = transformed(fields[0], delta, width - degree)
            right = [0] * len(left)
            rank_sum = 0
            for v, w in zip(nodes, weights, strict=True):
                rows = [0] * width
                for i, source in enumerate(fields):
                    for j in range(width):
                        rows[j] ^= source[j + i * v]
                rank_sum += binary_rank(rows)
                for j, value in enumerate(transformed(rows, w, len(left))):
                    right[j] ^= value
            assert left == right
            assert binary_rank(fields[0]) - degree <= binary_rank(left) <= rank_sum
            trials += 1
            equations += len(left)
    print(
        "Interpolation identities, rank tests, interior equations",
        identities,
        trials,
        equations,
    )


def carry_tests():
    """Check the actual opening values in both index systems, including carries."""
    checks = rectangles = splits = loss = 0
    for jump in (64, 128):
        for multiple in (3, 5, 7):
            for offset in (0, multiple - 1):
                for t in (2, 4):
                    for v in (0, 1, 3):
                        step = multiple * (jump + v)
                        size = step * t
                        row = sum(parity(1 + 8 * j, 3) << j for j in range(size))
                        cumulative = prefix(row, step, size)
                        for cut in (3, 4, 5):
                            scale = 1 << cut
                            groups = {}
                            for x in range(scale):
                                carry = (offset + multiple * x) // scale
                                groups.setdefault(carry, []).append(x)
                            for carry, xs in groups.items():
                                parts = {}
                                for x in xs:
                                    end = offset + multiple * x + (t - 1) * step
                                    extra = end // scale - carry
                                    rows = parts.setdefault(extra, {})
                                    low = end % scale
                                    assert low not in rows
                                    word = 0
                                    for z in range(jump // (2 * scale), jump // scale):
                                        start = offset + multiple * (x + scale * z)
                                        assert start < step
                                        address = low + scale * (
                                            carry + extra + multiple * z
                                        )
                                        assert address == start + (t - 1) * step
                                        mark = (
                                            sum(
                                                (row >> (start + i * step)) & 1
                                                for i in range(t)
                                            )
                                            % 2
                                        )
                                        assert (cumulative >> address) & 1 == mark
                                        word = word * 2 + mark
                                        checks += 1
                                    rows[low] = word
                                assert len(parts) <= 2
                                whole = binary_rank(
                                    [
                                        w
                                        for piece in parts.values()
                                        for w in piece.values()
                                    ]
                                )
                                best = max(
                                    binary_rank(piece.values())
                                    for piece in parts.values()
                                )
                                assert 2 * best >= whole
                                splits += int(len(parts) == 2)
                                rectangles += 1
                                loss += int(best < whole)
    assert splits and loss
    print(
        "Address checks, rectangles, splits, strict rank losses",
        checks,
        rectangles,
        splits,
        loss,
    )


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    started = process_time()
    bounds(inert_primes())
    minor_checks()
    shift_tests()
    carry_tests()
    print("CPU", process_time() - started)
