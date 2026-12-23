"""Certify zero contributions in the first two paired coefficient queries."""

from hashlib import sha256
from math import isqrt
from pathlib import Path
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import fmpz

from grid_parallel_identities import FILES
from grid_parallel_pelldisk import prime_segments
from grid_parallel_pelldiskmid import WIDTH, ZERO_BOUND, M, T
from grid_parallel_pelldiskmidprobe import OFFSETS, STEP, codes, fake_pair
from grid_parallel_pelldiskmidtheta import lanes, sections
from grid_scalar_double import compile_native
from grid_strip_holdout import small_primes
from sieve import prime_stats

SIZE = WIDTH >> 6
TOP = 4 * (WIDTH - 8)
STRIDE = 256


def witnesses(q):
    for r in small_primes(317):
        if r > 2:
            squares = np.zeros(r, bool)
            squares[np.arange(r) ** 2 % r] = True
            yield r, pow(2, q, r), squares


def certify(base, indices, primes, tests):
    """For each p=1 mod 8, find a witness that p*N is nonsquare."""
    needs = primes % 8 == 1
    if not needs.any():
        return 0, 0
    k = base - STRIDE * indices[needs]
    p = primes[needs]
    count = len(p)
    for r, power, squares in tests:
        keep = squares[(p % r) * (1 + (k % r) * power) % r]
        if not keep.any():
            return count, r
        k, p = k[keep], p[keep]
    raise AssertionError(f"Unresolved p*N square check for {k[0]}, {p[0]}")


def small_screen(q, base, length, limit, tests):
    """Work in descending k. Toggle each hit once per power of the prime."""
    ordinary = np.ones(length, bool)
    possible = ordinary.copy()
    checked = largest = 0
    for p in small_primes(limit):
        if p == 2:
            continue
        modulus = p
        root = (base + pow(2, -q, p)) * pow(STRIDE, -1, p) % p
        if root >= length:
            continue
        ordinary[root::p] = False
        odd = np.zeros_like(ordinary[root::p])
        index = root
        while index < length:
            k = base - STRIDE * index
            assert (1 + k * pow(2, q, modulus)) % modulus == 0
            assert (index - root) % p == 0
            odd[(index - root) // p :: modulus // p] ^= True
            modulus *= p
            index = (base + pow(2, -q, modulus)) * pow(STRIDE, -1, modulus) % modulus
        if p % 8 == 1:
            indices = root + p * np.flatnonzero(odd)
            n, last = certify(base, indices, np.full_like(indices, p), tests)
            checked += n
            largest = max(largest, last)
        possible[root::p] &= ~odd
    return ordinary, possible, checked, largest


def roots(primes, base, inverse):
    """Divide k0 + 2^(-q) by 256 modulo each odd prime."""
    values = base + inverse
    for _ in range(8):
        values = (values + primes * (values & 1)) >> 1
    return values % primes


def odd_hits(q, base, indices, divisors, archived):
    """Verify each live strike by positive powering and check all higher powers."""
    odd = np.ones(len(indices), bool)
    for i, (index, p) in enumerate(
        zip(indices.tolist(), divisors.tolist(), strict=True)
    ):
        if archived:
            assert fmpz(p).is_prime()
        k = base - STRIDE * index
        modulus = p * p
        residue = (1 + k * pow(2, q, modulus)) % modulus
        assert residue % p == 0
        while residue == 0:
            odd[i] = not odd[i]
            modulus *= p
            residue = (1 + k * pow(2, q, modulus)) % modulus
    return odd


def batches(q, bases, ordinary, possible, segments, tests, archived=False):
    checked = largest = even = 0
    for p in segments:
        if not len(p):
            continue
        if p[-1] < 1 << 31:
            inverse = np.ones_like(p)
            for bit in bin(q)[2:]:
                inverse = inverse * inverse % p
                if bit == "1":
                    inverse = (inverse + p * (inverse & 1)) >> 1
        else:
            inverse = np.fromiter((pow(2, -q, v) for v in p.tolist()), np.int64, len(p))
        for side, base in enumerate(bases):
            first = roots(p, base, inverse)
            while True:
                inside = first < possible.shape[1]
                if not inside.any():
                    break
                row = first[inside]
                live = possible[side, row]
                indices = row[live]
                primes = p[inside][live]
                odd = odd_hits(q, base, indices, primes, archived)
                even += len(odd) - int(odd.sum())
                n, last = certify(base, indices[odd], primes[odd], tests)
                checked += n
                largest = max(largest, last)
                ordinary[side, indices] = False
                possible[side, indices[odd]] = False
                first += p
    return checked, largest, even


def trial_segments():
    count, total = prime_stats(ZERO_BOUND)
    for primes in prime_segments(ZERO_BOUND, T):
        count += len(primes)
        total += int(primes.sum())
        yield primes
    assert (count, total) == prime_stats(T)


def archived_segments():
    for filename, digest in FILES.items():
        raw = Path(filename).read_bytes()
        assert sha256(raw).hexdigest() == digest
        shift = 26 if filename.endswith("u64le") else 32
        entries = (np.frombuffer(raw, "<u8") >> shift).astype(np.int64)
        primes = np.unique(entries[entries > T])
        assert np.all(primes % 2 == 1)
        for start in range(0, len(primes), 1 << 16):
            yield primes[start : start + (1 << 16)]


def report(words, ordinary, possible):
    assert not np.any(ordinary & ~possible)
    subset = words & 3
    masks = (subset & 1 != 0, subset & 2 != 0, subset == 3, subset != 0)
    out = []
    for name, flags in (("trial", ordinary), ("parity", possible)):
        counts = [int(np.count_nonzero(flags & mask)) for mask in masks]
        assert counts[0] + counts[1] - counts[2] == counts[3]
        packed = np.packbits(flags[:, ::-1].T, bitorder="little")
        print(name, *counts, int(flags.sum()), sha256(packed).hexdigest())
        out.append(tuple(counts))
    return tuple(out)


def reduced():
    """Check every odd k below the first square against exact counts."""
    for q in (11, 12):
        length = 1 << (q - 10)
        bases = range(STRIDE * length - 1, STRIDE * (length - 1), -2)
        tests = list(witnesses(q))
        rows = [small_screen(q, b, length, 7, tests) for b in bases]
        ordinary = np.stack([row[0] for row in rows])
        possible = np.stack([row[1] for row in rows])
        batches(q, bases, ordinary, possible, prime_segments(7, 97), tests)
        kept = marks = composite_marks = 0
        labels = []
        for side, base in enumerate(bases):
            for index in range(length):
                n = 1 + ((base - STRIDE * index) << q)
                if side == index == 0:
                    assert n == ((1 << (q - 1)) - 1) ** 2
                    continue
                assert isqrt(n) ** 2 != n
                for previous in labels:
                    assert isqrt(n * previous) ** 2 != n * previous
                labels.append(n)
                residual = n
                expected = True
                for p in small_primes(97):
                    exponent = 0
                    while residual % p == 0:
                        residual //= p
                        exponent += 1
                    expected &= exponent % 2 == 0
                assert ordinary[side, index] == (residual == n)
                assert possible[side, index] == expected
                kept += expected
                parity = 0
                for y in range(1, isqrt(n // 8) + 1):
                    rest = n - 8 * y * y
                    parity ^= int(isqrt(rest) ** 2 == rest)
                assert expected or not parity
                marks += parity
                composite_marks += parity and residual != n
        counts = len(labels), kept, marks, composite_marks
        print("Reduced q, labels, kept, marks, marked trial composites", q, *counts)
        assert counts == {11: (255, 81, 52, 19), 12: (511, 152, 95, 19)}[q]


def resolve_words(words, ordinary, possible):
    """Measure single-source decoding for the first group with certified zeros."""
    keep = np.any(possible, axis=0)
    single = np.any(ordinary, axis=0) & ~np.all(possible, axis=0)
    for side, base in enumerate((TOP - 1, TOP + 1)):
        for exponent in small_primes(base.bit_length()):
            if M % exponent:
                continue
            for u in range(3, 1 + int(fmpz(base).root(exponent)), 2):
                index, remainder = divmod(base - u**exponent, STRIDE)
                if not remainder and ordinary[side, index]:
                    single[index] = False
    allowed = np.flatnonzero(keep)
    visible = words[allowed]
    targets = single[allowed] & (visible & 3 != 0)
    print("Eligible with trigger", int(targets.sum()))
    assert targets.sum() == 179138
    for length in (20, 22, 24, 26, 28, 30, 32):
        truncated = visible & ((1 << length) - 1)
        _, first, counts = np.unique(truncated, return_index=True, return_counts=True)
        candidates = first[(counts == 1) & targets[first]]
        print("Bits and unambiguous targets", length, len(candidates))
        if length == 24:
            assert len(candidates) == 175332
    assert len(candidates) == 178328
    original = [134134520, 133649272, 133651384]
    for label in original:
        index = (WIDTH - 8 - label) // 64
        print(
            "Old collision", label, hex(int(words[index])), possible[:, index].tolist()
        )
    eligible = allowed[candidates]
    i, j = fake_pair(words[eligible], words[eligible[0]])
    triple = eligible[[i, j, 0]]
    labels = WIDTH - 8 - 64 * triple
    assert words[triple[0]] ^ words[triple[1]] == words[triple[2]]
    assert labels.tolist() == [133710968, 133589240, 133845944]
    signs = 2 * ordinary[1, triple].astype(int) - 1
    print(
        "Ambiguous triple",
        labels.tolist(),
        (4 * labels + signs).tolist(),
        [hex(int(w)) for w in words[triple]],
    )


def remaining_sections(words, possible):
    """Intersect the four theta sources with the proven zero masks."""
    rows = words[::-1] & 3
    section_counts = np.zeros(3, np.int64)
    lengths = np.zeros(3, np.int64)
    before = np.zeros(3, np.int64)
    coprime = np.zeros(3, np.int64)
    counts = np.zeros((4, 3), np.int64)
    for sign, flags in zip((-1, 1), possible, strict=True):
        k = STRIDE * np.arange(SIZE) + (224 + sign)
        lane, factors = lanes(k, M)
        assert not np.any(flags[::-1] & (lane == 4))
        active = rows * flags[::-1]
        for _, factor, section in sections(M, sign, lane, factors):
            selected = active[section]
            for col, bitmask in enumerate((1, 2, 3)):
                if np.any(rows[section] & bitmask):
                    before[col] += len(selected)
                hits = np.count_nonzero(selected & bitmask)
                if hits:
                    section_counts[col] += 1
                    lengths[col] += len(selected)
                    counts[lane[section.start], col] += hits
                    if factor == 1:
                        coprime[col] += hits
    assert tuple(counts.sum(axis=0)) == (156740, 156300, 234655)
    assert tuple(section_counts) == (182, 176, 194)
    assert tuple(coprime) == (133322, 133088, 199691)
    assert (before[2], lengths[2]) == (2621417, 2621170)
    assert tuple(counts[:, 2]) == (59563, 59281, 57646, 58165)
    print("Sections with live terms", section_counts)
    print("Lengths of sections after 3 and 5 only", before)
    print("Lengths of active sections", lengths)
    print("Terms coprime to 15", coprime)
    print("Terms by form", counts)


def prize():
    with TemporaryDirectory() as directory:
        exe = compile_native(directory, "grid_parallel_pelldiskseries")
        words = codes(exe, SIZE, OFFSETS[0], STEP)
    padding = OFFSETS[0] // 8
    words[padding:] = words[:-padding].copy()
    words[:padding] = 0
    bases = (TOP - 1, TOP + 1)
    assert [b - STRIDE * padding for b in bases] == [536805599, 536805601]
    assert [b - STRIDE * (SIZE - 1) for b in bases] == [223, 225]
    tests = list(witnesses(M))
    results = [small_screen(M, b, SIZE, ZERO_BOUND, tests) for b in bases]
    ordinary = np.stack([result[0] for result in results])
    possible = np.stack([result[1] for result in results])
    print("Small, nonsquare witnesses and largest modulus", [r[2:] for r in results])
    initial = report(words, ordinary, possible)
    assert initial[1] == (262566, 261719, 131147, 393138)
    for label, segments, archived in (
        ("Through T", trial_segments(), False),
        ("Archives", archived_segments(), True),
    ):
        stats = batches(M, bases, ordinary, possible, segments, tests, archived)
        print(label, "nonsquare witnesses, largest modulus, even hits", *stats)
        counts = report(words, ordinary, possible)
        if archived:
            assert sha256(
                np.packbits(possible[:, ::-1].T, bitorder="little")
            ).hexdigest() == (
                "d64ec93fa483106be060a2d986a0cb868aa240758a0ffeaf397957b8307829e4"
            )
            assert counts == (
                (126524, 126484, 63363, 189645),
                (156740, 156300, 78385, 234655),
            )
            first, second, shared, union = counts[1]
            assert (
                int(np.count_nonzero(possible & np.isin(words & 3, [1, 2])))
                == union - shared
            )
            print(
                "First alone, second alone, shared, XOR",
                first - shared,
                second - shared,
                shared,
                union - shared,
            )
        else:
            assert counts == (
                (130444, 130417, 65283, 195578),
                (161125, 160721, 80534, 241312),
            )
    resolve_words(words, ordinary, possible)
    remaining_sections(words, possible)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    start = process_time()
    reduced()
    prize()
    print(
        "CPU seconds, excluding compiler and row subprocesses", process_time() - start
    )
