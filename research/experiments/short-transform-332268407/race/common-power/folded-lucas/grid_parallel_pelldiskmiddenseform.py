"""Two class-number projections and the high dyadic layers of the dense row."""

import ctypes
from math import gcd, isqrt
from tempfile import TemporaryDirectory
from time import process_time

import gmpy2 as gmp
import numpy as np
from flint import ctx

from grid_parallel_pelldiskmiddense import (
    SIZE,
    Q,
    R,
    Z,
    tail_from_remainder,
    word_from_poly,
)
from grid_parallel_pelldiskmiddensebelow import possible
from grid_parallel_pelldiskmiddensecheck import literal
from grid_parallel_pelldiskmiddenseimplicit import tail_by_recurrence
from grid_parallel_pelldiskmiddenseprobe import PREFIX
from grid_parallel_pelldiskmiddensereuse import present, replay
from grid_scalar_double import compile_native
from grid_strip_holdout import small_primes

LAST = 1 + 30 * (SIZE - 1)
START = {19: 31, 91: 3}


def reduced_forms(d):
    forms = []
    for a in range(1, isqrt(d // 3) + 1):
        for b in range(-a + 1, a + 1):
            c, rem = divmod(d + b * b, 4 * a)
            if rem or c < a or (c == a and b < 0) or gcd(a, b, c) != 1:
                continue
            forms.append((a, b, c))
    return forms


def direct(d, n):
    hits = 0
    for y in range(1, isqrt(4 * n // d) + 1):
        x2 = 4 * n - d * y * y
        hits += x2 > 0 and isqrt(x2) ** 2 == x2
    return hits % 2


def reduced():
    assert reduced_forms(19) == [(1, 1, 5)]
    assert reduced_forms(91) == [(1, 1, 23), (5, 3, 5)]
    for d, j0 in START.items():
        assert j0 % 4 == 3 and (1 + 30 * j0) % d == 0
        for q in (4, 8, 12):
            flags = []
            for t in range(64):
                j = j0 + 4 * d * t
                n = 1 + ((1 + 30 * j) << q)
                value = direct(d, n)
                assert value == literal(n)
                flags.append(value)
            print("Direct parity d, q, cases, marks", d, q, len(flags), sum(flags))


def anchors(d, q, c, largest):
    """Enumerate X = sign + r*2^(2a-1) for a=q/4+c below q/2."""
    bound = isqrt((4 * largest) >> (4 * c))
    scale = pow(2, q // 2 + 2 * c - 1, 15 * d)
    for sign in (-1, 1):
        for r in range((-sign * d) % 8, bound + 1, 8):
            if (sign + scale * r) ** 2 % (15 * d) == 1:
                yield r, sign


def residues(p, width):
    """Repeat the indicator of 120*t square mod p and allow a shift below p."""
    squares = {i * i % p for i in range(p)}
    bits = gmp.mpz(sum(1 << t for t in range(p) if 120 * t % p in squares))
    step = p
    while step < width + p:
        bits |= bits << step
        step *= 2
    return gmp.f_mod_2exp(bits, width + p)


def filters(d, q, c, k0, patterns):
    m = q // 2
    result = []
    for p, mask in patterns:
        lead = pow(2, m - 2 * c, p)
        quad = pow(2, m + 2 * c - 2, p)
        inverse = pow(120 * d * lead, -1, p)
        result.append((p, mask, lead * k0, quad, inverse))
    return result


def layer(d, q, c, width, patterns):
    j0 = START[d]
    k0 = 1 + 30 * j0
    largest = k0 + 120 * d * (width - 1)
    full = (gmp.mpz(1) << width) - 1
    tests = filters(d, q, c, k0, patterns)
    count = last = 0
    survivors = []
    for r, sign in anchors(d, q, c, largest):
        count += 1
        current = full
        for p, mask, base, quad, inverse in tests:
            shift = (base - quad * r * r - sign * r) * inverse % p
            current &= mask >> shift
            last = max(last, p)
            if not current:
                break
        while current:
            t = gmp.bit_scan1(current)
            survivors.append((r, sign, t))
            current = gmp.bit_clear(current, t)
    return count, last, survivors


def eliminate(d, q, width):
    patterns = [(p, residues(p, width)) for p in small_primes(173) if p > 5 and d % p]
    start = process_time()
    for c in range(8, -1, -1):
        count, last, survivors = layer(d, q, c, width, patterns)
        assert not survivors
        print("d, offset, anchors and last prime", d, c, count, last)
    print("Layer CPU seconds", round(process_time() - start, 5))


def projection_control():
    """Check both translated residue masks against literal perfect squares."""
    q = 12
    width = 4096
    for d, j0 in START.items():
        patterns = [
            (p, residues(p, width)) for p in small_primes(173) if p > 5 and d % p
        ]
        count, _, survivors = layer(d, q, 0, width, patterns)
        k0 = 1 + 30 * j0
        reference = []
        for r, sign in anchors(d, q, 0, k0 + 120 * d * (width - 1)):
            for t in range(width):
                k = k0 + 120 * d * t
                square, rem = divmod((k << 6) - (r * r << 4) - sign * r, d)
                if not rem and square >= 0 and isqrt(square) ** 2 == square:
                    reference.append((r, sign, t))
        assert reference and survivors == reference
        print("Fixed projection d, pairs, squares", d, count * width, len(reference))


def labels(d):
    return [
        (d * u * u - 1) // 30
        for u in range(1, isqrt(LAST // d) + 1)
        if d * u * u % 30 == 1
    ]


def tail(indices):
    residue = sum((Z.pow_mod(j, R) for j in indices), 0 * Z)
    value = word_from_poly(tail_from_remainder(residue, SIZE))
    assert value == tail_by_recurrence(indices)
    return f"{value:054x}"


def high():
    combined = []
    for d, j0 in START.items():
        support = labels(d)
        assert all((j - j0) % (4 * d) == 0 for j in support)
        prefix = 0
        for j in support:
            k = 1 + 30 * j
            exponent = 0
            while k % 19 == 0:
                k //= 19
                exponent += 1
            assert (exponent % 2 == 1) == (d == 19)
            if j < PREFIX:
                prefix ^= (1 << 25) | (j // 4)
        print(
            "High d, positions, prefix, tail",
            d,
            len(support),
            hex(prefix),
            tail(support),
        )
        combined.extend(support)
    old = labels(1)
    assert len(set(old + combined)) == len(old) + len(combined) == 11289
    print("New and combined tails", tail(combined), tail(old + combined))
    return combined


def masks(clean, possible):
    for d in START:
        support = np.array(labels(d))
        eligible = present(clean, support)
        allowed = present(possible, support)
        assert np.all(~eligible | allowed)
        assert (int(eligible.sum()), int(allowed.sum())) == {
            19: (198, 222),
            91: (116, 121),
        }[d]
        print(
            "d, eligible, possible, forced cancellations",
            d,
            int(eligible.sum()),
            int(allowed.sum()),
            int((~allowed).sum()),
        )


def native_filter(folder):
    library = compile_native(
        folder, "grid_parallel_pelldiskmiddenseform", "-shared", "-fPIC"
    )
    fn = ctypes.CDLL(library).filter_rows
    vector = np.ctypeslib.ndpointer(dtype=np.uint32, ndim=1, flags="C_CONTIGUOUS")
    word = ctypes.c_uint32
    fn.argtypes = [word, vector, word, vector, word, vector]
    fn.restype = None
    return fn


def project(fn, q, c, width):
    """Test the projected square equation on every (w,j) of the original form."""
    a = q // 4 + c
    _, weights = possible(c, 1 + 30 * (width - 1))
    moduli = [7 * 11 * 13 * 17] + [p for p in small_primes(277) if p >= 19]
    shifts = np.empty((len(weights), len(moduli)), dtype=np.uint32)
    values = np.asarray(weights, dtype=np.int64)
    for i, p in enumerate(moduli):
        lead = 25 * pow(2, q - 2 * a - 2, p) % p
        offset = (5 * values + pow(2, 2 * a, p) * values * values) % p
        shifts[:, i] = (lead - offset) * pow(30 * lead, -1, p) % p
    counts = np.empty(len(weights), dtype=np.uint32)
    primes = np.asarray(moduli[1:], dtype=np.uint32)
    fn(width, primes, len(primes), shifts.ravel(), len(weights), counts)
    return weights, counts


def control(fn):
    q = 44
    for c, width in ((3, 1 << 17), (4, 1 << 17), (5, 1 << 21)):
        weights, counts = project(fn, q, c, width)
        a = q // 4 + c
        for w, count in zip(weights, counts, strict=True):
            actual = 0
            for j in range(width):
                square = (
                    (25 * (1 + 30 * j) << (q - 2 * a - 2)) - 5 * w - (w * w << (2 * a))
                )
                if square >= 0 and isqrt(square) ** 2 == square:
                    actual += 1
            assert actual == count
        print(
            "Control q, offset, pairs, surviving squares",
            q,
            c,
            len(weights) * width,
            int(counts.sum()),
        )


def original(fn, c):
    start = process_time()
    weights, counts = project(fn, Q, c, SIZE)
    print(
        "Original offset, weights, pairs, survivors, CPU seconds",
        c,
        len(weights),
        len(weights) * SIZE,
        int(counts.sum()),
        round(process_time() - start, 5),
    )
    assert not counts.any()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    reduced()
    projection_control()
    assert Q >= 44 and Q % 4 == 0 and LAST < 1 << 32
    for d, j0 in START.items():
        eliminate(d, Q, (SIZE - 1 - j0) // (4 * d) + 1)
    high()
    with TemporaryDirectory() as folder:
        fn = native_filter(folder)
        control(fn)
        for c in range(7, -1, -1):
            original(fn, c)
    masks(*replay())
