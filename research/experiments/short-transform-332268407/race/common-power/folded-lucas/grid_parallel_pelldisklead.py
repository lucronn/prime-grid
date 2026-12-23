"""Extract one coefficient per candidate and prune its immediate predecessors."""

from math import isqrt
from time import process_time

import gmpy2 as gmp
import numpy as np
from flint import ctx, fmpz

from grid_parallel_pellconstant import reduce_moduli, tree
from grid_parallel_pelldisk import SHIFT, H, M, T, build_z, sieve
from grid_parallel_pelldiskfold import direct_count
from grid_parallel_pelldisklowlog import direct_masks
from grid_parallel_pelldisklowrank import gray
from grid_parallel_pelldiskmix import coefficients, intervals
from grid_parallel_pelldiskprune import least_root
from grid_strip_holdout import small_primes

DEPTH = M + 29
BOUND = 65536


def address(n, h):
    size = 1 << h
    k = (int(least_root(n, h + 3)) - 1) // 2
    cost = (n - 1) // 4
    if cost > 2 * min(k, size - 1 - k):
        return None
    row = gray(k)
    index, rem = divmod(cost + k * (size - 1 - k) - size * row.bit_count(), 2 * size)
    assert not rem and index >= 0
    return row, index


def start_at(threshold):
    """First t with 1 + 15*t at least threshold."""
    return (threshold + 13) // 15


def first_offset(d, width=H):
    """First t with (2d+1)(1+15t) >= 2*width*d."""
    return start_at((2 * width * d + 2 * d) // (2 * d + 1))


def strikes(z):
    primes = [gmp.mpz(p) for p in small_primes(BOUND) if p > 5]
    for p, z0 in zip(primes, reduce_moduli(tree(primes), z, True), strict=True):
        p = int(p)
        square = p * p
        yield p, int(z0) * pow(2, SHIFT, square) % square, pow(2, M, square)


def zero_branches(d, first, end, residues, *, width=H):
    """Screen signed offsets at a reverse step with dyadic grid width."""
    assert width > 0 and width.bit_count() == 1
    power = M + width.bit_length()
    c = 2 * d + 1
    n15 = (c * c + c - d * pow(2, power, 15)) % 15
    assert n15 % 3 and n15 % 5
    count = end - first
    flags = bytearray(count)
    for p, shift, step in residues:
        if c % p == 0:
            continue
        if p % 8 == 1 and p % 3 == n15 % 3 and (p * n15) % 5 in (1, 4):
            continue
        square = p * p
        b = c * c + c * shift + step * (c * (1 + 15 * first) - 2 * width * d)
        a = step * c * 15
        root = -b * pow(a, -1, square) % square
        one = root % p
        if one >= count:
            continue
        # Check the first-power strike independently using the original N recurrence.
        source = 1 + shift + step * (1 + 15 * (first + root))
        assert (c * source + c * (c - 1) - d * pow(2, power, square)) % square == 0
        old = flags[root::square]
        flags[one::p] = bytes([1]) * ((count - 1 - one) // p + 1)
        flags[root::square] = old
    return np.frombuffer(flags, dtype=np.uint8)


def sample_check(v, first, flags, residues, *, width=H):
    """At fixed positions enumerate all d from one and test n_d in the forward direction."""
    if not len(flags):
        return
    mask = (1 << v) - 1
    for i in np.linspace(0, len(flags) - 1, min(17, len(flags)), dtype=int):
        label = 1 + 15 * (first + int(i))
        last = label // (2 * (width - label))
        if v <= 6:
            offsets = [d for d in range(1, last + 1) if gray(d) & mask == 1 << (v - 1)]
        else:
            assert last == mask
            offsets = [mask]
        assert offsets
        zero = True
        for d in offsets:
            c = 2 * d + 1
            n15 = (c * (2 + 2 * d) - 2 * width * d) % 15
            for p, shift, step in residues:
                original = 1 + shift + step * label
                value = c * (original + 2 * d) - 2 * width * d * step
                if value % p or not value % (p * p):
                    continue
                if p % 8 != 1 or (p * n15) % 15 not in (1, 4):
                    break
            else:
                zero = False
                break
        assert bool(flags[i]) == zero


def grouped(v, eligible, residues, *, width=H):
    """All d whose Gray word has low v bits 100...0 belong to this branch."""
    low = (1 << v) - 1
    first = first_offset(low, width)
    middle = first_offset(low + 1, width)
    offsets = [low]
    while len(offsets) == 1 or offsets[-1] <= 64:
        d = offsets[-1]
        offsets.append(d + (1 if d % 2 else (2 << v) - 1))
    end = first_offset(offsets[-1], width)
    assert all((gray(d) & low) == 1 << (v - 1) for d in offsets)
    flags = zero_branches(low, first, end, residues, width=width)
    initial = int(flags[: middle - first].sum())
    initial_chosen = int(np.count_nonzero(flags[: middle - first] & eligible[first:middle]))
    for d in offsets[1:-1]:
        start = first_offset(d, width)
        flags[start - first :] &= zero_branches(d, start, end, residues, width=width)
    sample_check(v, first, flags, residues, width=width)
    return (
        len(eligible) - first,
        int(eligible[first:].sum()),
        middle - first,
        int(eligible[first:middle].sum()),
        initial,
        initial_chosen,
        end - first,
        int(eligible[first:end].sum()),
        int(flags.sum()),
        int(np.count_nonzero(flags & eligible[first:end])),
    )


def prize():
    start = process_time()
    z = build_z()
    assert 2 * SHIFT - 4 - DEPTH == 327_998_471 and H == 1 << 30
    assert 1 + 15 * (T - 1) == H - 3 and z.bit_length() + 32 < M - SHIFT
    packed, _ = sieve(z)
    eligible = np.unpackbits(np.frombuffer(packed, dtype=np.uint8), bitorder="little", count=T)
    residues = list(strikes(z))
    extra = np.zeros(10, dtype=np.int64)
    assert first_offset((1 << 27) - 1) == T - 1 and first_offset((1 << 28) - 1) == T
    for v in range(1, 28):
        result = grouped(v, eligible, residues)
        extra += result
        if v <= 7 or v >= 25:
            print("v, pairs of counts for all and screened labels", v, *result)
    print("Terms, single, single zeros, grouped, grouped zeros", *extra)
    assert tuple(extra[:6]) == (43428940, 5056330, 12564835, 1463348, 9830268, 1136225)
    assert tuple(extra[6:]) == (40282002, 4690314, 23200378, 2693486)
    print("CPU seconds", process_time() - start)


def check_frontier(h):
    """Read leading coefficients, compare every predecessor and invert the binary block."""
    size = 1 << h
    half = size // 2
    cutoff = h // 2
    parent = coefficients(h - 1, cutoff)
    output = coefficients(h, cutoff)
    marks = direct_masks(half // 2)
    total = extras = hits = 0
    for k in range(1, half):
        cost = k * (k + 1) % (2 * size)
        if not 0 < cost <= k:
            continue
        n = 1 + 4 * cost
        row, index = address(n, h)
        assert row == gray(k)
        expected = marks[cost // 2].bit_count() % 2
        assert (output[row] >> index) & 1 == expected
        if n % 240 == 17:
            assert direct_count(n) % 2 == expected and int(fmpz(n).is_prime()) <= expected
        # All possible parent coefficients tied to this bin, including the off-diagonal ones.
        entries = []
        raw = []
        for i in range(k, half):
            offset = i - k
            b = cost - offset * (size - 1 - i - k)
            if b <= 0:
                break
            word = gray(i)
            degree, rem = divmod(b + i * (half - 1 - i) - half * word.bit_count(), size)
            assert not rem
            entries.append(0 if degree < 0 else (parent[word] >> degree) & 1)
            raw.append(marks[b // 2].bit_count() % 2)
        assert raw[0] == expected
        for a, value in enumerate(entries):
            i = k + a
            check = inverse = 0
            for d in range(a, len(entries)):
                j = k + d
                free, required = intervals(gray(j))
                if gray(i) & ~free == required:
                    check ^= entries[d]
                if (gray(j) ^ gray(i)) & i == 0:
                    inverse ^= raw[d]
            assert check == raw[a] and inverse == value
        total += 1
        extras += len(entries) - 1
        hits += expected
    return total, extras, hits


def check_windows():
    """Compare all grouped screening decisions with positive x²+8y² counts on a small grid."""
    m = 32
    q = 21
    width = 64
    z = 15
    top = (1 << m) * width
    size = top // 2
    hits = checked = 0
    for t in range(start_at(width)):
        n = 1 + (z << q) + ((1 + 15 * t) << m)
        k = (n - 1) // 4
        assert k * k % (2 * size) == 0
        for d in range(1, 1 << 8):
            cost = k - d * (size - 1 - 2 * k - d)
            assert (cost > 0) == (t >= first_offset(d, width))
            if cost <= 0:
                break
            target = 1 + 4 * cost
            assert target == (2 * d + 1) * (n + 2 * d) - 4 * d * size
            x = direct_count(target) % 2
            assert x == int(fmpz(target).is_prime()) or (
                x and any(target % (p * p) == 0 for p in small_primes(isqrt(target)))
            )
            for p in small_primes(257):
                if target % p or target % (p * p) == 0:
                    continue
                if p % 8 != 1 or p % 3 != target % 3 or p * target % 5 not in (1, 4):
                    assert not x
            hits += x
            checked += 1
    print("Small shifted-grid corrections and hits", checked, hits)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for this replay")
    ctx.threads = 1
    results = [check_frontier(h) for h in range(3, 15)]
    print("Reduced labels, extra coefficients, hits", *np.sum(results, axis=0))
    check_windows()
    prize()
