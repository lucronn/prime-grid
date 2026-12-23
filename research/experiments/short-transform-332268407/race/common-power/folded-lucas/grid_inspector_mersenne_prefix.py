"""Check the two sign choices and the smaller inverse-eta sections."""

import resource
from math import isqrt
from time import process_time

from flint import ctx, nmod_poly

from grid_inspector_mersenne_bins import compose_binary, inverse_table
from grid_inspector_mersenne_cubic import indicator, indices


def pentagonal(i):
    return i * (3 * i - 1) // 2


def theta(i, s=3):
    return i * (8 * i + s)


def direct(m):
    """Count the H_3 terms leaving a generalized pentagonal number."""
    bound = isqrt(32 * m + 9)
    left = (bound + 3) // 16
    right = (bound - 3) // 16
    total = 0
    for i in range(-left, right + 1):
        v = 24 * (m - theta(i)) + 1
        total += isqrt(v) ** 2 == v
    return total, left + right + 1


def check_signs():
    pairs = positives = visits = 0
    for p in range(3, 42, 2):
        target = (1 << p) - 1
        binary = set()
        for v in range(1, isqrt(target // 6) + 1, 2):
            t2 = target - 6 * v * v
            t = isqrt(t2)
            if t * t == t2:
                binary.add((t, v))

        by_residue = [set(), set()]
        for z in range(2, isqrt(5 * target // 2) + 1, 2):
            rem = 5 * target - 2 * z * z
            u = isqrt(rem // 3)
            if 3 * u * u != rem:
                continue
            signed_z = z if z % 3 == 1 else -z
            signed_u = u if (u - signed_z) % 5 == 0 else -u
            assert signed_z % 3 == 1 and (signed_u - signed_z) % 5 == 0
            t = (3 * signed_u + 2 * signed_z) // 5
            v = (signed_u - signed_z) // 5
            assert t % 3 == 1 and t * t + 6 * v * v == target
            branch = by_residue[z // 2 % 2]
            key = abs(t), abs(v)
            assert key not in branch
            branch.add(key)
        assert by_residue[0] == by_residue[1] == binary
        parity = sum(target % d == 0 for d in range(1, isqrt(target) + 1, 2)) % 2
        assert len(binary) % 2 == parity
        pairs += len(binary)
        positives += parity
        if p >= 5:
            value, tests = direct(((1 << (p - 5)) - 1) // 3)
            assert value % 2 == parity
            visits += tests
    print(
        "Exponents, pairs per sign, odd parities, direct visits",
        20,
        pairs,
        positives,
        visits,
    )


def eta_inverse(size):
    """Compute Q and D using only a short prefix of the existing B table."""
    prefix = inverse_table((size + 6) // 8)
    q = prefix.pow_trunc(8, size - 1).left_shift(1)
    bound = isqrt(size)
    support = sorted(n for i in range(-bound, bound + 1) if (n := pentagonal(i)) < size)
    d = compose_binary(support, q, size).inverse_series_trunc(size)
    return q, d


def section_product(q, d, size, s):
    bound = isqrt(size)
    support = sorted(n for i in range(-bound, bound + 1) if (n := theta(i, s)) < size)
    nested = compose_binary(support, q, size)
    return d.pow_trunc(1 if s == 1 else 7, size).mul_low(nested, size)


def stencil(size):
    offsets = [0]
    for j in range(1, size.bit_length()):
        for i in range(j):
            n = (1 << i) + (1 << j) - 1
            if n < size:
                offsets.append(n)
    return indicator(size, offsets)


def check_tables():
    p_max = 21
    n_max = 1 << (p_max - 3)
    large_size = 5 * n_max - 1
    mid_size = (n_max - 1) // 3 + 1
    small_size = mid_size // 4 + 1

    start = process_time()
    b = inverse_table(large_size)
    u = indicator(large_size, indices(large_size, 1))
    large = b.pow_trunc(5, large_size).mul_low(u, large_size)
    print("B^5 U entries, CPU ms", large_size, 1000 * (process_time() - start))
    start = process_time()
    _, d = eta_inverse(mid_size)
    print("D entries, CPU ms", mid_size, 1000 * (process_time() - start))
    start = process_time()
    q, short_d = eta_inverse(small_size)
    small = section_product(q, short_d, small_size, 3)
    print("D^7 H_3(Q) entries, CPU ms", small_size, 1000 * (process_time() - start))
    assert short_d == d.truncate(small_size)
    assert d.pow_trunc(3, mid_size) == b.truncate(mid_size)

    g = section_product(q, short_d, small_size, 1)
    assert g == nmod_poly([int(d[4 * i]) for i in range(small_size)], 2)
    assert small == nmod_poly([int(d[4 * i + 1]) for i in range(small_size)], 2)
    assert small == g.mul_low(stencil(small_size), small_size)

    f_size = mid_size // 2
    f = nmod_poly([int(d[2 * i]) for i in range(f_size)], 2)
    log_f = f.derivative().left_shift(1).mul_low(f.inverse_series_trunc(f_size), f_size)
    assert log_f == (stencil(f_size) + 1).left_shift(1).truncate(f_size)

    for p in range(3, p_max + 1, 2):
        n = 1 << (p - 3)
        target = 8 * n - 1
        expect = sum(target % d == 0 for d in range(1, isqrt(target) + 1)) % 2
        old = sum(int(large[5 * n - 1 - 4 ** (j + 1)]) for j in range((p - 1) // 2))
        assert large[5 * n - 2] == d[(n - 1) // 3] == old % 2 == expect
        if p >= 5:
            assert small[(n // 4 - 1) // 3] == expect
        if p >= 11:
            assert (
                sum(int(x) for x in stencil((n // 4 - 1) // 3 + 1))
                == (p - 6) * (p - 7) // 2
            )
    print(
        "Indices checked in both sections and the logarithmic derivative",
        small_size,
        f_size,
    )


def split_rows(m, d):
    """Separate the pentagonal and H_3 rows modulo d, preserving signed indices."""
    by_residue = [[] for _ in range(d)]
    for i in range(2 * d):
        by_residue[pentagonal(i) % d].append(i)
    assert all(len(pair) == 2 for pair in by_residue)
    assert len({theta(j) % d for j in range(d)}) == d
    checked = hits = 0
    width = isqrt(m)
    for b in range(d):
        support = set()
        for a in by_residue[(m - theta(b)) % d]:
            for i in range(-width // (2 * d) - 2, width // (2 * d) + 2):
                n = pentagonal(a + 2 * d * i)
                if n <= m:
                    support.add(m - n)
        for j in range(-width // d - 2, width // d + 2):
            n = theta(b + d * j)
            if n <= m:
                checked += 1
                hits += n in support
    return hits, checked


def check_split():
    m = (4**13 - 1) // 3
    count, length = direct(m)
    for a in range(6):
        hits, visits = split_rows(m, 4**a)
        assert (hits, visits) == (count, length)
    print("Dissection target, exact hits, visits at every depth", m, count, visits)
    for p in (21, 31, 41):
        m = ((1 << (p - 5)) - 1) // 3
        start = process_time()
        count, visits = direct(m)
        print(
            "Direct p, hits, visits, CPU ms",
            p,
            count,
            visits,
            1000 * (process_time() - start),
        )


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (8, 9))
    ctx.threads = 1
    check_signs()
    check_tables()
    check_split()
