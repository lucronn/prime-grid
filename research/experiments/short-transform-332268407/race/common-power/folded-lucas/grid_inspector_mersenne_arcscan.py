"""Stream the odd C, D pairs of the dyadic Mersenne line filter."""

import resource
from math import comb, isqrt
from time import process_time


def floor_sum(n, mod, slope, offset):
    """Sum floor((slope*i+offset)/mod) on 0 <= i < n by Euclidean division."""
    result = 0
    while True:
        q, slope = divmod(slope, mod)
        result += q * n * (n - 1) // 2
        q, offset = divmod(offset, mod)
        result += q * n
        n, offset = divmod(slope * n + offset, mod)
        if n == 0:
            return result
        slope, mod = mod, slope


def near(n, mod, slope, offset, width):
    if 2 * width >= mod:
        yield from range(n)
        return

    def count(length):
        return floor_sum(length, mod, slope, offset + width) - floor_sum(
            length, mod, slope, offset - width - 1
        )

    def recurse(lo, hi, nlo, nhi):
        if nlo == nhi:
            return
        if hi - lo == nhi - nlo:
            yield from range(lo, hi)
            return
        mid = (lo + hi) // 2
        nmid = count(mid)
        yield from recurse(lo, mid, nlo, nmid)
        yield from recurse(mid, hi, nmid, nhi)

    yield from recurse(0, n, 0, count(n))


def base_root(d, m):
    """Root one modulo four, known modulo 2^(4m)."""
    r = 1
    for j in range(2, 4 * m):
        if ((r * r + d) >> (j + 1)) & 1:
            r += 1 << j
    return r


def coefficients(d, m, step):
    r = base_root(d, m)
    mod = 1 << (4 * m)
    inv = pow(r, -1, mod)
    b = (-step // 2 * inv) % mod
    a = (-step * step // 8 * inv**3) % mod
    return a, b, r


def proposed(a, b, c, mod, limit, size, kmax, run, den, stats):
    # Choose the least curvature among the inspected strides.
    best = mod
    for k in range(1, kmax + 1):
        residue = (a * k * k + mod // 2) % mod - mod // 2
        if abs(residue) < best:
            best = abs(residue)
            stride = k
            curve = residue
    if best * den > mod:
        stats[0] += 1
        yield from range(size)
        return
    for initial in range(stride):
        for start in range(initial, size, stride * run):
            length = min(run, (size - start + stride - 1) // stride)
            stats[1] += 1
            offset = (a * start * start + b * start + c) % mod
            slope = (stride * (2 * a * start + b) + curve * (length - 1)) % mod
            width = limit + best * ((length - 1) ** 2 // 4)
            for t in near(length, mod, slope, offset, width):
                yield start + stride * t


def row(d, m, R, limit, kmax, run, den, stats):
    mod = 1 << (4 * m)
    step = (1 << (2 * m)) // R
    a, b, c = coefficients(d, m, step)
    for z in proposed(a, b, c, mod, limit, 7 * R, kmax, run, den, stats):
        stats[2] += 1
        root = (a * z * z + b * z + c) % mod
        D = d + step * z
        for r in (root, mod - root):
            for C in range(r, limit + 1, mod):
                yield C, D


def scan(m, p):
    assert m >= 2 and 4 * m + 1 <= p < 6 * m
    T = 1 << ((2 * m - 4) // 33)
    R = T**11
    step = (1 << (2 * m)) // R
    limit = isqrt(1 << (p + 2 * m + 4))
    stats = [0, 0, 0]
    for d in range(7, step, 8):
        yield from row(d, m, R, limit, T**8, T**2, T**6, stats)


def brute(m, limit):
    """Straight enumeration of all possible odd D, with independent square lifts."""
    mod = 1 << (4 * m)
    for D in range(7, 7 * (1 << (2 * m)), 8):
        r = base_root(D, m)
        for u in (r, mod - r):
            for C in range(u, limit + 1, mod):
                yield C, D


def check_small(m, p, a, kmax, run, den):
    R = 1 << a
    step = (1 << (2 * m)) // R
    assert 3 * a + 4 <= 2 * m
    limit = isqrt(1 << (p + 2 * m + 4))
    stats = [0, 0, 0]
    result = []
    for d in range(7, step, 8):
        result.extend(row(d, m, R, limit, kmax, run, den, stats))
    assert sorted(result) == sorted(brute(m, limit))
    assert all((C * C + D) % (2 << (4 * m)) == 0 for C, D in result)
    print(
        "m,p,rows,all D,bad rows,runs,D checked,output",
        m,
        p,
        step // 8,
        7 * (1 << (2 * m - 3)),
        *stats,
        len(result),
    )


def quartic(u, v, b, m):
    mod = 1 << (4 * m)
    step = 1 << b
    d = u * u + 6 * v * v
    r = base_root(d, m)
    roots = [r]
    inv = pow(r, -1, mod)
    delta = [0, 2 * u * step, step * step, 0, 0]
    for j in range(1, 5):
        num = delta[j] + sum(roots[i] * roots[j - i] for i in range(1, j))
        assert num % 2 == 0
        roots.append((-num // 2 * inv) % mod)
    return roots


def section(poly, mod, n, lengths, width):
    """Propagate an exact error allowance during successive degree reductions."""
    d = len(poly) - 1
    if d == 1:
        yield from near(n, mod, poly[1], poly[0], width)
        return
    run = lengths[d - 2]
    # A short last block gets the same stride budget as a full one.
    budget = lengths[d - 1] if d <= len(lengths) else n
    maximum = max(1, budget // run)
    error, k = min(
        (abs((poly[d] * pow(k, d, mod) + mod // 2) % mod - mod // 2), k)
        for k in range(1, maximum + 1)
    )
    for j in range(k):
        for start in range(j, n, k * run):
            length = min(run, (n - start + k - 1) // k)
            lower = [
                sum(poly[i] * comb(i, h) * start ** (i - h) for i in range(h, d + 1))
                * k**h
                % mod
                for h in range(d)
            ]
            for t in section(
                lower, mod, length, lengths, width + error * (length - 1) ** d
            ):
                yield start + k * t


def check_quartic():
    m = 40
    b = 34
    mod = 1 << (4 * m)
    width = mod // 32
    count = 0
    for u in range(1, 20, 2):
        for v in range(1, 20, 2):
            poly = quartic(u, v, b, m)
            retrieved = list(section(poly, mod, 64, (2, 4, 16), width))
            assert len(retrieved) == len(set(retrieved))
            for z in range(64):
                c = sum(val * z**i for i, val in enumerate(poly)) % mod
                d = (u + (z << b)) ** 2 + 6 * v * v
                assert (c * c + d) % (2 * mod) == 0
                if min(c, mod - c) <= width:
                    count += 1
                    assert z in retrieved
    print("quartic positions and true hits", 6400, count)


def check_rows():
    m = 19
    p = 77
    T = 2
    R = T**11
    step = (1 << (2 * m)) // R
    mod = 1 << (4 * m)
    limit = isqrt(1 << (p + 2 * m + 4))
    stats = [0, 0, 0]
    total = 0
    for j in range(20):
        d = 8 * ((325781 * j + 1921) % (step // 8)) + 7
        actual = list(row(d, m, R, limit, T**8, T**2, T**6, stats))
        a, b, c = coefficients(d, m, step)
        expected = []
        for z in range(7 * R):
            root = (a * z * z + b * z + c) % mod
            D = d + step * z
            assert (root * root + D) % (2 * mod) == 0
            if min(root, mod - root) <= limit:
                expected.append((min(root, mod - root), D))
        assert sorted(actual) == sorted(expected)
        total += len(actual)
    print(
        "sampled rows,all D,bad rows,runs,D checked,output",
        20,
        20 * 7 * R,
        *stats,
        total,
    )


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (5, 6))
    start = process_time()
    for m in range(3, 7):
        p = 4 * m + 1
        assert sorted(scan(m, p)) == sorted(brute(m, isqrt(1 << (p + 2 * m + 4))))
    check_small(7, 29, 3, 8, 4, 16)
    check_small(8, 33, 4, 16, 4, 32)
    check_small(9, 37, 4, 16, 4, 32)
    check_rows()
    check_quartic()
    print("CPU seconds", process_time() - start)
