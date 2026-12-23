"""Build and apply the full binary readout on the final Proth numerator row."""

from math import isqrt
from random import Random
from time import process_time

import numpy as np
from flint import ctx, nmod_poly
from gmpy2 import mpz, t_mod_2exp

from proth_diffusion_pascalcode import alphabet
from proth_diffusion_pascalcubic import certified_sets
from proth_diffusion_pascalrank import packed
from proth_diffusion_pascalstrips import sweep
from proth_diffusion_recode import impose
from proth_eta import COUNT, pentagonal


def partition_prefix(size):
    """One quarter-length stream per triangular residue, using P=E^3 P^4."""
    assert size >= 4 and size & (size - 1) == 0 and size % 3 == 1
    p = mpz(1)
    n = 1
    while n < size:
        n *= 4
        start = process_time()
        slots = [mpz(0)] * 4
        for i in range(isqrt(2 * n), -1, -1):
            t = i * (i + 1) // 2
            if t < n:
                shift, slot = divmod(t, 4)
                slots[slot] ^= t_mod_2exp(p, n // 4 - shift) << shift
        # Unpack only one slice from each stream at a time.
        columns = [
            np.frombuffer(w.to_bytes((n + 31) // 32, "little"), dtype=np.uint8)
            for w in slots
        ]
        target = bytearray((n + 7) // 8)
        step = 1 << 15
        for offset in range(0, len(columns[0]), step):
            data = np.stack(
                [
                    np.unpackbits(col[offset : offset + step], bitorder="little")
                    for col in columns
                ],
                axis=1,
            )
            chunk = np.packbits(data, bitorder="little").tobytes()
            amount = min(len(chunk), len(target) - 4 * offset)
            target[4 * offset : 4 * offset + amount] = chunk[:amount]
        p = t_mod_2exp(mpz.from_bytes(target, "little"), n)
        if n >= 1 << 18:
            print(
                "Partition length, weight, last step CPU",
                n,
                p.bit_count(),
                round(process_time() - start, 6),
            )
    return p


def multiply(bits, terms, size):
    product = mpz(0)
    for shift in terms:
        if shift < size:
            product ^= t_mod_2exp(bits, size - shift) << shift
    return product


def readout(p, support, size):
    """Divide by the sparse polynomial J with binary Frobenius powers."""
    inverse = p
    stride = 1
    while stride < size:
        inverse = multiply(inverse, (j * stride for j in support), size)
        stride *= 2
    assert multiply(inverse, support, size) == p
    return inverse


def euler_terms(size):
    terms = [0]
    for j in range(1, isqrt(size) + 1):
        for sign in (-1, 1):
            n = j * (3 * j + sign) // 2
            if n < size:
                terms.append(n)
    return np.array(terms, dtype=np.int32)


def verify_partition(p, terms, size):
    """Check E times P on the initial segment and on scattered high coefficients."""
    n = min(size, 1 << 16)
    inverse = nmod_poly(pentagonal(1, n), 2).inverse_series_trunc(n)
    assert all(int(inverse[i]) == p.bit_test(i) for i in range(n))
    if n < size:
        # Each signed pentagonal position occurs once modulo two.
        raw = np.frombuffer(p.to_bytes(size // 8, "little"), dtype=np.uint8)
        rng = Random(9177)
        probes = [size - 1, *rng.sample(range(n, size - 1), 1023)]
        for j in probes:
            locations = j - terms[terms <= j]
            assert not int(
                np.bitwise_xor.reduce((raw[locations // 8] >> (locations % 8)) & 1)
            )
        print("Independent inverse prefix, scattered equations", n, len(probes))


def reversed_numerator(hits, terms, size):
    """Reverse the bits of the truncated product E times the given partial H row."""
    output = np.zeros(size // 8, dtype=np.uint8)
    for t in hits:
        positions = size - 1 - t - terms[terms < size - t]
        np.bitwise_xor.at(
            output, positions // 8, (1 << (positions % 8)).astype(np.uint8)
        )
    return mpz.from_bytes(output.tobytes(), "little")


def project(kernel, numerator, size, field, support):
    """Apply all 2k rows by shifted inner products and recover H(alpha)."""
    degree = max(support)
    window = 0
    for i in range(degree):
        parity = (numerator & (kernel << i)).bit_count() % 2
        window |= parity << (degree - 1 - i)
    overflow = multiply(mpz(window), support, 2 * degree) >> degree
    remainder = field([int(overflow.bit_test(j)) for j in range(degree)])
    return window, field.gen() ** size * remainder


def grouped_words(p, codes, width, weights):
    """Sum a complete residue class by one bilateral theta multiplication."""
    step = width * width
    offset = 2 * (step - 1) // 3
    row_size = width * len(codes)
    size = step * len(codes)
    data = t_mod_2exp(p, size).to_bytes(size // 8, "little")
    rows = np.frombuffer(data, dtype=np.uint8).reshape(row_size, width // 8)
    direct = [0] * (width // 2)
    for position, word in weights.items():
        direct[(position % width) // 2] ^= word
    seen = set()
    for a in range(width // 2):
        start = 3 * a * (a + 1)
        base, i = divmod(offset - start, width)
        # Select one column of the interleaved partition sequence.
        bits = (rows[:, i // 8] >> (i % 8)) & 1
        source = mpz.from_bytes(
            np.packbits(bits, bitorder="little").tobytes(), "little"
        )
        bound = isqrt(row_size // (3 * width)) + 1
        shifts = (3 * u * (width * u + 2 * a + 1) for u in range(-bound, bound + 1))
        block = multiply(source, shifts, row_size)
        word = 0
        for t, code in enumerate(codes):
            j = base + width * t
            if j >= 0 and block.bit_test(j):
                word ^= code
        residue = (start % width) // 2
        assert residue not in seen and direct[residue] == word
        seen.add(residue)
    basis = {}
    impose(basis, direct)
    assert len(set(direct)) == len(direct) and all(direct)
    assert len(basis) == min(40, len(direct))
    print("Distinct nonzero group sums, binary rank", len(direct), len(basis))


def triangular_ranks(p, field):
    """Restrict weights to actual triangular positions on six smaller grids."""
    codes = [packed((field.gen() ** t).to_list()) for t in range(64)]
    for depth in range(4, 10):
        step = 4**depth
        offset = 2 * (step - 1) // 3
        last = 63 * step + offset
        weights = {}
        total = 0
        for index in range(isqrt(last // 3) + 1):
            position = 3 * index * (index + 1)
            if position > last:
                break
            word = 0
            first = (position - offset + step - 1) // step
            for t in range(first, 64):
                if p.bit_test(step * t + offset - position):
                    word ^= codes[t]
            weights[position] = word
            total ^= word
        raw, _, _ = sweep(2 * depth + 3, 64)
        actual = 0
        for t, hit in enumerate(raw):
            if hit:
                actual ^= codes[t]
        assert actual == total
        grouped_words(p, codes, 1 << depth, weights)
        width = 1 << (depth - 3)
        bases = [{} for _ in range(width // 2)]
        previous = -1
        for position, word in weights.items():
            if position < width * width:
                continue
            column, row = divmod(position, width)
            assert row % 2 == 0 and column > previous
            previous = column
            impose(bases[row // 2], [word])
        assert all(len(basis) == 40 for basis in bases)
        print(
            "Depth, triangular positions, nonzero words, full spans",
            depth,
            len(weights),
            sum(bool(v) for v in weights.values()),
            len(bases),
        )


def run():
    start = process_time()
    ctx.threads = 1
    field = alphabet(20)
    support = [i for i, c in enumerate(field.modulus()) if c]
    high, rays = certified_sets()
    for size in (256, 4096, COUNT):
        terms = euler_terms(size)
        p = partition_prefix(size)
        verify_partition(p, terms, size)
        before = process_time()
        kernel = readout(p, support, size)
        print(
            "Length, kernel weight, sparse division and check CPU",
            size,
            kernel.bit_count(),
            round(process_time() - before, 5),
        )
        # For each input, at least one of the final 40 coefficients sees it iff
        # the corresponding backward window has a nonzero bit.
        union = kernel
        for step in (1, 2, 4, 8, 16):
            union |= union << step
        union |= union << 8
        used = t_mod_2exp(union, size).bit_count()
        assert used == size
        print("Input positions seen", used)
        hits = {t for t in high ^ rays if t < size}
        if size != COUNT:
            hits.update({size - 1, size // 2})
        before = process_time()
        numerator = reversed_numerator(hits, terms, size)
        encoded = process_time()
        window, word = project(kernel, numerator, size, field, support)
        after = process_time()
        assert word == sum((field.gen() ** t for t in hits), field.zero())
        if size != COUNT:
            h = nmod_poly([int(i in hits) for i in range(size)], 2)
            e = nmod_poly(pentagonal(1, size), 2)
            j = nmod_poly([int(c) for c in field.modulus()], 2)
            product = e.mul_low(h, size)
            assert numerator == packed(int(product[i]) for i in reversed(range(size)))
            inv = (j * e).inverse_series_trunc(size)
            assert kernel == packed(map(int, inv))
            v = j.inverse_series_trunc(size).mul_low(h, size)
            assert window == packed(int(v[i]) for i in range(size - 40, size))
        else:
            assert (p.bit_count(), kernel.bit_count()) == (33_552_599, 33_553_097)
            assert window == 0x22626048CB
            assert packed(word.to_list()) == 0x0E73DC541A
            triangular_ranks(p, field)
        print(
            "Partial numerator weight, window, sum, prepare and apply CPU",
            numerator.bit_count(),
            hex(window),
            hex(packed(word.to_list())),
            round(encoded - before, 5),
            round(after - encoded, 5),
        )
    print("Readout CPU seconds", round(process_time() - start, 5))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    run()
