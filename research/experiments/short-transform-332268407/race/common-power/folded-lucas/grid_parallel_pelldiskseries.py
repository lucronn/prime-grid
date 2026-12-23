"""Use one packed inverse section for all the shifted-disk parity queries."""

from argparse import ArgumentParser
from hashlib import sha256
from math import isqrt
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np
from flint import arb, ctx, nmod_poly

from grid_parallel_pelldisk import SHIFT, M, T
from grid_parallel_pelldisketa import inverse_unit, multiply, power, theta
from grid_parallel_pelldiskfold import direct_count
from grid_parallel_pelldiskmask import CAPACITY, CLEAN, descend
from grid_scalar_double import compile_native
from grid_strip_holdout import small_primes


def apply(exe, mode, length, data):
    assert len(data) == (length + 7) // 8
    result = run(
        ["rtk", "proxy", exe, mode, str(length)], input=data, capture_output=True, check=True
    )
    assert len(result.stdout) == len(data)
    return result.stdout


def pack(poly, length):
    value = sum(int(b) << i for i, b in enumerate(poly.coeffs()))
    return value.to_bytes((length + 7) // 8, "little")


def series(n):
    result = nmod_poly([], 2)
    for i in range(1, isqrt(15 * n) + 1):
        if i * i % 15 == 1:
            result[(i * i - 1) // 15] = 1
    return result


def literal_tests(exe):
    """Use FLINT's generic composition for both random and actual sections."""
    rng = Random(20261219)
    z = nmod_poly([0, 1], 2)
    for n in (1, 63, 64, 65, 127, 128, 129, 290, 513, 1024, 1031):
        raw = rng.getrandbits(n)
        data = raw.to_bytes((n + 7) // 8, "little")
        inputs = nmod_poly([(raw >> i) & 1 for i in range(n)], 2)
        r = series(n)
        d = r + z * r.derivative()
        t = z * r.pow_trunc(15, n)
        expected = inputs.compose_mod(t, z**n).mul_low(d, n)
        marks = apply(exe, "marks", n, data)
        assert marks == pack(expected, n)
        assert apply(exe, "samples", n, marks) == data

    checked = 0
    for step, shift, count in ((16, 1, 128), (256, 1, 19), (256, 241, 17)):
        c = (step + shift - 17) // 15
        n = c + step * (count - 1) + 1
        r = series(n)
        t = z * r.pow_trunc(15, n)
        v = z
        width = 2
        while width < n:
            width = min(n, 2 * width)
            modulus = z**width
            value = t.truncate(width).compose_mod(v, modulus)
            slope = t.derivative().truncate(width).compose_mod(v, modulus)
            v += (z + value).mul_low(slope.inverse_series_trunc(width), width)
        assert t.compose_mod(v, z**n) == z
        h = r.compose_mod(v, z**n)
        full = h.pow_trunc(shift, n)
        samples = nmod_poly([int(full[c + step * i]) for i in range(count)], 2)
        data = pack(samples, count)
        if step == 16:
            seed = nmod_poly([int(r[16 * i]) for i in range(count)], 2)
            assert apply(exe, "initial", count, pack(seed, count)) == data
        marks = apply(exe, "marks", count, data)
        values = [direct_count(shift + step * (1 + 15 * i)) % 2 for i in range(count)]
        assert pack(nmod_poly(values, 2), count) == marks
        checked += count
    print("Literal FLINT compositions, circle checks", 11, checked)


def seed_and_reference(n):
    """Seed from a unary theta. Independently toggle the complete positive circle pairs."""
    cap = 17 + 240 * (n - 1)
    x = np.arange(1, isqrt(cap) + 1, 2, dtype=np.int64)
    left = (x[x**2 % 240 == 1] ** 2 - 1) // 240
    y = np.arange(4, isqrt(cap) + 1, 4, dtype=np.int64)
    right = (y[y**2 % 240 == 16] ** 2 - 16) // 240
    seed = np.zeros(n, dtype=np.uint8)
    seed[left] = 1
    packed = np.packbits(seed, bitorder="little").tobytes()
    del seed
    reference = np.zeros(n, dtype=np.uint8)
    for j in right:
        stop = np.searchsorted(left, n - j)
        reference[left[:stop] + j] ^= 1
    return packed, reference


def progression_sieve(n):
    """Trial division through the true square root, independently of the theta calculation."""
    top = 17 + 240 * (n - 1)
    prime = bytearray([1]) * n
    squarefree = bytearray(prime)
    for p in small_primes(isqrt(top)):
        if p <= 5:
            continue
        first = -17 * pow(240, -1, p) % p
        if 17 + 240 * first == p:
            first += p
        if first < n:
            prime[first::p] = bytes(1 + (n - 1 - first) // p)
        square = p * p
        first = -17 * pow(240, -1, square) % square
        if first < n:
            squarefree[first::square] = bytes(1 + (n - 1 - first) // square)
    return np.frombuffer(prime, np.uint8), np.frombuffer(squarefree, np.uint8)


def query_controls(marks, prime, squarefree):
    """Exercise the selector at the actual tree depth on a reduced-width progression."""
    # These are reduced labels. Use a fixed sparse subset with the actual disk's cardinality.
    chosen = np.flatnonzero(squarefree[::8])[:CLEAN].astype(np.int32) * 8
    assert len(chosen) == CLEAN
    leaves = np.full(CAPACITY, -1, np.int32)
    leaves[:CLEAN] = chosen
    rng = np.random.default_rng(20261219)
    calls = 0

    def answer(group):
        nonlocal calls
        calls += 1
        positions = group[group >= 0]
        parity = int(np.bitwise_xor.reduce(marks[positions]))
        assert parity == int(prime[positions].sum()) % 2
        return parity

    results = []
    for _ in range(4):
        calls = 0
        rng.shuffle(leaves)
        first = leaves[: CAPACITY // 2]
        if answer(first):
            pick = descend(first, answer)
        else:
            rng.shuffle(leaves)
            pick = descend(leaves, answer)
        assert calls in (23, 24)
        results.append((calls, int(pick), bool(pick >= 0 and prime[pick])))
    print("Queries, index and prime outcome", results)
    assert {row[0] for row in results} == {23, 24}


def wide_test(exe, n):
    start = perf_counter()
    seed, reference = seed_and_reference(n)
    begin = perf_counter()
    samples = apply(exe, "initial", n, seed)
    middle = perf_counter()
    result = apply(exe, "marks", n, samples)
    end = perf_counter()
    marks = np.unpackbits(np.frombuffer(result, np.uint8), bitorder="little", count=n)
    assert np.array_equal(marks, reference)
    del reference
    before = perf_counter()
    prime, squarefree = progression_sieve(n)
    after = perf_counter()
    assert np.all(prime <= squarefree) and np.array_equal(prime, marks & squarefree)
    print(
        "Labels, marks, primes, composite marks", n, marks.sum(), prime.sum(), (marks ^ prime).sum()
    )
    print(
        "Seed and direct circles, samples, decode, direct sieve seconds",
        *(round(v, 5) for v in (begin - start, middle - begin, end - middle, after - before)),
    )
    print("Samples, marks SHA-256", sha256(samples).hexdigest(), sha256(result).hexdigest())
    if n == T:
        assert (int(marks.sum()), int(prime.sum())) == (12_761_785, 11_919_723)
        query_controls(marks, prime, squarefree)


def tail(exe, depth, low, length):
    """Compute the correction in the terminal lambda coordinate at even depth."""
    assert depth % 2 == 0 and low % 8 == 1
    modulus = 8 << (length - 1).bit_length()
    p = (-low * pow(15 * pow(5, depth, modulus), -1, modulus)) % modulus
    assert p % 8 == 1
    exponent = (p - 1) // 8
    data = run(
        ["rtk", "proxy", exe, "correction", str(length), str(exponent)],
        capture_output=True,
        check=True,
    ).stdout
    assert len(data) == (length + 7) // 8
    return exponent, data


def finite_ladder(depth, length):
    """Iterate the quintic relation in u, without constructing an inverse nome."""
    value = 0b10
    unit = 1
    for j in range(1, depth + 1):
        e = 0
        for _ in range(length):
            fourth = power(e, 4, length)
            fifth = multiply(fourth, e, length)
            new = multiply(value, 1 ^ fifth, length) ^ fourth ^ fifth
            if e == new:
                break
            e = new
        else:
            raise ArithmeticError("Quintic iteration failed to reach the specified precision")
        top = power(1 ^ power(e, 3, length) ^ fourth, 5, length)
        ratio = multiply(top, power(1 ^ fifth, length - 4, length), length)
        unit = multiply(unit, power(ratio, pow(5**j, -1, length), length), length)
        value = multiply(fifth, power(1 ^ fifth, length - 1, length), length)
    return unit, value


def tail_controls(exe):
    """Compare terminal correction against full reversion and independent circles."""
    _, prefix = tail(exe, 143_067_654, 1, 1024)
    # Independent triangular substitution in FLINT, packed low bit first.
    assert (
        sha256(prefix).hexdigest()
        == "caa7b2999638b1729b3f85067d17dc7ab75af62671f2bb811fc96bf75e6eada3"
    )
    n = 2048
    lam = theta()
    unit = inverse_unit(lam, n)
    root = pow(15, -1, n)
    prefactor = multiply(power(3, 98 * root % n, n), power(7, 70 * root % n, n), n)
    for depth in (0, 2):
        truncated, terminal = finite_ladder(depth, n)
        eighth = power(terminal, 8, n)
        for step, shift in ((16, 1), (256, 241)):
            c = (shift + step - 17) // 15
            last = c + step * (n // step - 1)
            size = 1 + last // (8 * 5**depth)
            _, data = tail(exe, depth, shift + step, size)
            coefficients = int.from_bytes(data, "little")
            correction = 0
            for i in reversed(range(size)):
                correction = multiply(correction, eighth, n) ^ (coefficients >> i & 1)
            exponent = (shift + step) * root % n
            raw = multiply(prefactor, power(truncated, exponent, n), n)
            repaired = multiply(raw, correction, n)
            exact = multiply(prefactor, power(unit, exponent, n), n)
            changes = 0
            for t in range(n // step):
                pos = c + t * step
                changes += (raw ^ repaired) >> pos & 1
                assert (exact ^ repaired) >> pos & 1 == 0
                weight = power(unit, t, n // step)
                answer = (
                    sum(
                        (repaired >> (c + step * j) & 1) * (weight >> (t - j) & 1)
                        for j in range(t + 1)
                    )
                    % 2
                )
                assert answer == direct_count(shift + step * (1 + 15 * t)) % 2
            print(
                "Depth, step, shift, sample bits, changed bits",
                depth,
                step,
                shift,
                n // step,
                changes,
            )


def full_tail(exe):
    depth = 143_067_654
    ctx.prec = 160
    scale = arb(2) ** M / (120 * arb(5) ** depth)
    lo = (1 + 15 * (T - 1)) * scale
    size = int(lo.floor().unique_fmpz()) + 1
    assert size - 1 < lo and lo + scale < size
    assert arb(2) ** 332_192_805 < arb(5) ** depth < arb(2) ** 332_192_806
    assert arb(2) ** 332_192_831 < lo * arb(5) ** depth
    assert size == 58_457_512 and SHIFT > (size - 1).bit_length() + 3
    # K+B is 1 modulo the entire precision required for p.
    start = perf_counter()
    exponent, data = tail(exe, depth, 1, size)
    elapsed = perf_counter() - start
    assert exponent == 58_987_705
    assert int.from_bytes(data, "little").bit_count() == 29_230_776
    assert (
        sha256(data).hexdigest()
        == "4d55396901596abcbecb32c68706b9461f7d20f5eddfed5cc193ad1588c0e112"
    )
    print(
        "Correction length, exponent, terms, seconds",
        size,
        exponent,
        int.from_bytes(data, "little").bit_count(),
        round(elapsed, 5),
    )
    print("Correction SHA-256", sha256(data).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions to validate the series transform")
    ctx.threads = 1
    parser = ArgumentParser()
    parser.add_argument(
        "--full", action="store_true", help="include all reduced labels at disk width"
    )
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        binary = compile_native(tmp, Path(__file__).stem)
        literal_tests(binary)
        tail_controls(binary)
        wide_test(binary, 1 << 20)
        if args.full:
            wide_test(binary, T)
            full_tail(binary)
