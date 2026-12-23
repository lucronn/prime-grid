"""Test all parity channels on one reusable inverse-theta table."""

import resource
from math import isqrt
from time import process_time

from flint import ctx, fmpz, nmod_poly

from grid_inspector_mersenne_modular import expand_trace, trace_polynomial
from grid_inspector_mersenne_total import split_pairs, total_series


def compose_binary(powers, inner, size):
    """Evaluate a sorted support at inner, modulo x^size, by binary sections."""
    if not powers:
        return nmod_poly([], 2)
    if powers[-1] == 0:
        return nmod_poly([1], 2)
    if len(powers) == 1:
        return inner.pow_trunc(powers[0], size)
    evens = [n // 2 for n in powers if not n % 2]
    odds = [n // 2 for n in powers if n % 2]
    short = inner.truncate((size + 1) // 2)
    even = compose_binary(evens, short, (size + 1) // 2)
    odd = compose_binary(odds, short, size // 2)
    return even.pow_trunc(2, size) + inner.mul_low(odd.pow_trunc(2, size), size)


def inverse_table(size, direct=False):
    """B with Q(x)=x B(x)^8 the compositional inverse of Delta."""
    if size <= 2:
        return nmod_poly([1, 1][:size], 2)
    prefix = inverse_table((size + 6) // 8, direct)
    indices = [n for i in range(isqrt(2 * size) + 1) if (n := i * (i + 1) // 2) < size]
    if direct:
        psi = [0] * size
        for n in indices:
            for i, bit in enumerate(prefix.pow_trunc(n, (size - 1 - n) // 8 + 1)):
                psi[n + 8 * i] ^= int(bit)
        return nmod_poly(psi, 2).inverse_series_trunc(size)
    inner = prefix.pow_trunc(8, size - 1).left_shift(1)
    return compose_binary(indices, inner, size).inverse_series_trunc(size)


def trace_check(level, powers):
    """Directly count odd differences of two squares, without an inverse."""
    limit = 65535
    bits = bytearray((limit + 1) // 8)
    width = 1 << level
    for center in range(width, limit // 2 + 2, 2 * width):
        for offset in range(center - 1, 0, -2):
            n = center**2 - offset**2
            if n > limit:
                break
            bits[n // 8] ^= 1 << (n % 8)
    assert int.from_bytes(bits, "little") == expand_trace(powers)
    return sum(x.bit_count() for x in bits)


def read_channel(table, powers, shift, width):
    """Read coefficients at h*2^shift-1 for every h in [1,width]."""
    stride = 1 << (shift - 3)
    support = []
    for h in range(1, width + 1):
        parity = 0
        for power in powers:
            offset = h * stride - (power + 1) // 8
            if offset >= 0:
                parity ^= int(table[offset])
        if parity:
            support.append(h)
    if width == 1:
        return int(bool(support))
    delta = [0] * (width + 1)
    for i in range(1, isqrt(width) + 1, 2):
        delta[i * i] = 1
    return compose_binary(support, nmod_poly(delta, 2), width + 1)


def check_progressions(table, polynomials):
    checks = hits = 0
    width = 127
    for j, powers in polynomials.items():
        pairs = split_pairs(width << (16 - j - 2), j)
        for shift in range(j + 2, 17):
            section = read_channel(table, powers, shift, width)
            for h in range(1, width + 1):
                want = pairs[h << (shift - j - 2)]
                assert section[h] == want
                checks += 1
                hits += want
    print("Dilated indices and ones", checks, hits)


def check_mersenne(table, polynomials):
    total = total_series(((1 << 20) - 1) // 3)
    positive = []
    for p in range(3, 24, 2):
        n = (1 << p) - 1
        got = {
            j for j, powers in polynomials.items() if read_channel(table, powers, p, 1)
        }
        want = set()
        for d in range(1, isqrt(n) + 1, 2):
            if n % d == 0:
                pair_sum = d + n // d
                want.symmetric_difference_update(
                    ((pair_sum & -pair_sum).bit_length() - 2,)
                )
        assert got == {j for j in want if j in polynomials}
        assert p - 1 in want
        want.remove(p - 1)
        nontrivial = {j for j in got if j <= p // 3}
        assert nontrivial == want
        if nontrivial:
            positive.append((p, sorted(nontrivial)))
        prime = bool(fmpz(n).is_prime())
        assert (not nontrivial) == prime
        c = (total >> ((n - 7) // 24)) & 1
        assert c == (len(nontrivial) + 1) % 2
        assert bool(c and all(j > (2 * p + 3) // 11 for j in nontrivial)) == prime
    print("Odd exponents 3 through 23 with odd nontrivial levels", positive)


def main():
    polynomials = {j: trace_polynomial(j) for j in range(2, 8)}
    print(
        "Trace populations",
        [trace_check(j, powers) for j, powers in polynomials.items()],
    )
    for size in range(1, 257):
        assert inverse_table(size) == inverse_table(size, True)
    for bits in (12, 14, 16, 18, 20):
        start = process_time()
        table = inverse_table(1 << bits)
        stop = process_time()
        direct_ms = None
        if bits <= 16:
            reference = inverse_table(1 << bits, True)
            direct_ms = round(1000 * (process_time() - stop), 3)
            assert table == reference
        print(
            "Table bits, binary ms, direct ms",
            bits,
            round(1000 * (stop - start), 3),
            direct_ms,
        )
    check_progressions(table, polynomials)
    check_mersenne(table, polynomials)


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (7, 8))
    ctx.threads = 1
    main()
