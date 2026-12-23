"""Adaptive prefix parities at one common step and one common series."""

from math import prod
from random import Random
from time import process_time

import gmpy2 as gmp
from flint import arb, ctx, fmpz

from proth_diffusion_filter import PROOF, SETUP, YEAR
from proth_diffusion_pascalarc import parity
from proth_diffusion_pascalshared import (
    HEIGHT,
    LIMIT,
    SHARED_BITS,
    STEP_BITS,
    M,
    S,
    psi,
)
from proth_diffusion_pascalwheel import certificate
from proth_diffusion_scalar import down, power
from proth_diffusion_weightsections import in_delta
from proth_eta_paths import substitute

WIDTHS = tuple(1 << k for k in range(22, 14, -1))


def probability():
    """Bound conditional hits with the same random slope in all lines."""
    log2 = arb(2).log()
    lower = 1 / (arb(".033751") * (M + 27) * log2)
    upper = 1 / (arb(".033746") * (M + 1) * log2)
    false = 1 / (arb(".033746") * (M + 1 - 100) * log2 * LIMIT) + arb(2) ** -50
    slack = arb(2) ** -1000
    assert 2 * STEP_BITS + SHARED_BITS - M - 27 == 7550
    assert 81 - 3775 + 2 + 24 + 46 + 4 < -3600
    assert (M + 1) * log2 > 100_000_000 * arb(10).log()
    assert M + 27 < 3 * S - 1
    assert pow(2, S, 3) * 2 % 3 == 1
    assert (3 * WIDTHS[0] * (1 + arb(1) / 1024) + 3) * arb("2.60") < 2**27
    for count, levels, floor in (
        (6, 33, ".5007389"),
        (7, 31, ".5019546"),
        (8, 30, ".5001136"),
    ):
        sizes = WIDTHS[:count]
        any_odd = sum(
            (size * lower - size * (size - 1) * upper**2)
            * prod(1 - other * upper for other in sizes[i + 1 :])
            for i, size in enumerate(sizes)
        )
        missed = sum(sizes) * arb.pi() * arb(".955") / (3 * 2**levels)
        success = any_odd - missed - sum(sizes) * false - slack
        assert success > arb(floor)
        print(
            "Lines, levels, positions, any odd, omissions, success floor",
            count,
            levels,
            sum(sizes),
            any_odd,
            missed,
            success,
        )
    shorter = 1 - prod(1 - (1 << i) * upper for i in range(22)) + slack
    assert shorter < arb(".451")
    print("22-query one-leaf upper", shorter)
    for slots in (1, 2):
        calls = 23 - (slots - 1)
        times = [
            (YEAR - SETUP - (slots + 1) * PROOF * cost) // calls for cost in (3, 4)
        ]
        print("Proof slots, calls, seconds per call at 3x and 4x", slots, calls, times)


def select(read, starts, stride, widths, slots=1):
    """Find an odd bracket using the zero prefix before each row."""
    if slots not in (1, 2) or len(starts) != len(widths):
        raise ValueError("Supply a start per line and one or two proof slots")
    for line, (start, width) in enumerate(zip(starts, widths, strict=True)):
        if not 0 <= start < stride or width < 1:
            raise ValueError(
                "Each line must begin in the first period and have positive length"
            )
        if not read(start + (width - 1) * stride):
            continue
        lo, hi = 0, width
        while hi - lo > slots:
            middle = (lo + hi) // 2
            if read(start + (middle - 1) * stride):
                hi = middle
            else:
                lo = middle
        return line, range(lo, hi)
    return None


def coefficient_row(g, height, low, levels, width):
    """S_{P,b}(g^(1+8b) f_H) followed by substitution of Delta."""
    size = width << height
    value = power(g, 1 + 8 * low, size)
    injection = 0
    for i in range(levels):
        offset = 2 << (2 * i)
        if offset >= size:
            break
        injection ^= value << offset
    result = injection % (1 << size)
    for j in range(height):
        result = down(result >> ((low >> j) & 1))
    return substitute(result, width)


def prefix(row, stride, width):
    """Multiply by the common geometric denominator's inverse, modulo z^width."""
    mask = (1 << width) - 1
    distance = stride
    while distance < width:
        row ^= (row << distance) & mask
        distance *= 2
    return row


def exhaustive():
    """Every bit assignment to three lines, including all multi-hit patterns."""
    widths = (8, 4, 2)
    starts = (0, 4, 6)
    stride = 7
    checked = multiple = 0
    for raw in range(1 << sum(widths)):
        mask = raw
        value = 0
        words = []
        for start, length in zip(starts, widths, strict=True):
            word = mask % (1 << length)
            words.append(word)
            mask >>= length
            for pos in range(length):
                value |= (word >> pos & 1) << (start + stride * pos)
        packed = prefix(value, stride, 8 * stride)
        odd = next((i for i, word in enumerate(words) if word.bit_count() % 2), None)
        for slots in (1, 2):
            calls = []

            def lookup(pos, packed=packed, calls=calls):
                calls.append(pos)
                return packed >> pos & 1

            result = select(lookup, starts, stride, widths, slots)
            if result is None:
                assert odd is None and len(calls) == 3
            else:
                row, indices = result
                assert row == odd and len(calls) == 5 - slots and len(indices) == slots
                assert sum(words[row] >> j & 1 for j in indices) == 1
                multiple += int(words[row].bit_count() > 1)
            checked += 1
    print("All trees, returns on odd lines with multiple marks", checked, multiple)


def reduced():
    """Compute every prefix on short lines three ways, then check both decoders."""
    timings = [0.0] * 4
    grids = bits = hits = primes = 0
    proposals = [0, 0]
    successful = [0, 0]
    s = 7
    small = ((5, 1, 4, 8), (6, 1, 8, 4), (5, 5, 4, 4), (6, 5, 4, 2))
    started = process_time()
    precision = max((3 * w * (j + 1) * t) << h for h, w, j, t in small)
    g = in_delta(psi(precision), precision)
    timings[0] = process_time() - started
    for h, wheel, jump, width in small:
        unit = 1 << (h + 3 - s)
        factor = wheel << s
        c = pow(factor, -1, 3)
        sizes = tuple(width >> i for i in range(width.bit_length() - 1))
        for e in range(unit):
            offset, rem = divmod(wheel * (c + 3 * e), unit)
            low = rem << (s - 3)
            starts = tuple(offset + 3 * wheel * y for y in range(jump // 2, jump))
            for levels in (1, 2, 5):
                started = process_time()
                size = width * 3 * wheel * (jump + 1)
                row = coefficient_row(g, h, low, levels, size)
                timings[0] += process_time() - started
                for slope in range(2):
                    stride = 3 * wheel * (jump + slope)
                    assert max(starts) < stride
                    started = process_time()
                    series = prefix(row, stride, size)
                    timings[1] += process_time() - started
                    marks = {}
                    proofs = {}
                    for y, start in enumerate(starts, jump // 2):
                        numbers = [
                            1
                            + factor * (c + 3 * e + 3 * unit * (y + i * (jump + slope)))
                            for i in range(width)
                        ]
                        assert numbers[-1] < 1 << (3 * s - 1)
                        started = process_time()
                        expected = [parity(n, levels) for n in numbers]
                        timings[2] += process_time() - started
                        started = process_time()
                        flags = [certificate(n, s) for n in numbers]
                        timings[3] += process_time() - started
                        assert flags == [bool(fmpz(n).is_prime()) for n in numbers]
                        running = 0
                        for i, n in enumerate(numbers):
                            index = start + i * stride
                            assert n == 1 + 8 * low + (index << (h + 3))
                            assert row >> index & 1 == expected[i]
                            running ^= expected[i]
                            assert series >> index & 1 == running
                        marks[start] = expected
                        proofs[start] = flags
                        bits += width
                        hits += sum(expected)
                        primes += sum(flags)
                    for turn in range(len(starts)):
                        chosen = tuple(
                            starts[(turn + i) % len(starts)] for i in range(len(sizes))
                        )
                        first = next(
                            (
                                i
                                for i, begin in enumerate(chosen)
                                if sum(marks[begin][: sizes[i]]) % 2
                            ),
                            None,
                        )
                        for slots in (1, 2):
                            found = select(
                                lambda index, series=series: series >> index & 1,
                                chosen,
                                stride,
                                sizes,
                                slots,
                            )
                            if first is None:
                                assert found is None
                                continue
                            line, indices = found
                            assert line == first and len(indices) == slots
                            start = chosen[line]
                            assert sum(marks[start][i] for i in indices) == 1
                            proposals[slots - 1] += 1
                            successful[slots - 1] += int(
                                any(proofs[start][i] for i in indices)
                            )
                        grids += 1
    print(
        "Reduced draws, bits, marks, primes, proposed brackets, successful",
        grids,
        bits,
        hits,
        primes,
        proposals,
        successful,
    )
    print(
        "CPU series construction, cumulative XOR, direct count, direct proof", timings
    )


def control():
    """Generate the actual-width requests, then time a path with supplied bits."""
    started = process_time()
    rng = Random(20261220)
    wheel = gmp.primorial(LIMIT) // 6
    assert wheel.bit_length() == 24_197_141 and wheel % 3 == 2
    assert wheel >> (wheel.bit_length() - 30) == 694_922_730
    one = gmp.mpz(1)
    e = gmp.mpz(rng.getrandbits(SHARED_BITS))
    slope = gmp.mpz(rng.getrandbits(STEP_BITS - 10))
    jump = (one << STEP_BITS) + slope
    stride = 3 * wheel * jump
    offset, rem = gmp.f_divmod_2exp(wheel * (1 + 3 * e), SHARED_BITS)
    assert 0 <= offset < 3 * wheel
    low = rem << (S - 3)
    starts = []
    checks = 0
    for size in WIDTHS:
        y = (one << (STEP_BITS - 1)) + gmp.mpz(rng.getrandbits(STEP_BITS - 1))
        start = offset + 3 * wheel * y
        starts.append(start)
        assert 0 <= start < stride and start.bit_length() + HEIGHT + 3 >= M + 2
        last = start + stride * (size - 1)
        assert last.bit_length() + HEIGHT + 3 <= M + 27
        for p in (1_000_003, 1_000_033, 1_000_037):
            scale = pow(2, SHARED_BITS, p)
            r = (1 + 3 * (e % p)) % p
            for index in (0, 1, size // 2, size - 1):
                shift = (y % p + index * (jump % p)) % p
                norm = 1 + pow(2, S, p) * (wheel % p) * (r + 3 * scale * shift)
                address = (start % p + index * (stride % p)) % p
                assert (
                    norm - 1 - 8 * (low % p) - pow(2, HEIGHT + 3, p) * address
                ) % p == 0
                checks += 1
    built = process_time()
    assert len(set(starts)) == len(starts)
    print(
        "Common low and stride bits, start bits, modular checks, CPU",
        low.bit_length(),
        stride.bit_length(),
        [value.bit_length() for value in starts],
        checks,
        built - started,
    )
    # Supply one mark in the final line. This times only the selection logic.
    target = WIDTHS[-1] * 2 // 3
    hit = starts[-1] + stride * target
    for slots in (1, 2):
        calls = 0

        def supplied(index):
            nonlocal calls
            calls += 1
            return index >= hit and (index - hit) % stride == 0

        before = process_time()
        line, indices = select(supplied, starts, stride, WIDTHS, slots)
        assert line == len(WIDTHS) - 1 and target in indices and calls == 24 - slots
        print(
            "Supplied bits only, slots, queries, CPU",
            slots,
            calls,
            process_time() - before,
        )


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    begin = process_time()
    probability()
    exhaustive()
    reduced()
    control()
    print("Total CPU", process_time() - begin)
