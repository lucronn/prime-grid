"""Check the first norm-minus-one convergent at small exact squarefree kernels."""

from math import gcd, isqrt


def kernel(base, k):
    # A prime factor sees the base at order 4k. Remove small primes
    # until the decreasing residual has at most two factors left.
    n = base**(2 * k) + 1
    q, y, d = 1, 1, 4 * k + 1
    while d**3 <= n:
        if n % d == 0:
            count = 0
            while n % d == 0:
                count += 1
                n //= d
            if count % 2:
                q *= d
            y *= d**(count // 2)
        d += 4 * k
    z = isqrt(n)
    if z * z == n:
        y *= z
    else:
        q *= n
    assert q * y * y == base**(2 * k) + 1 and q % 8 == 1
    return q, y


def negative_solutions(q, largest):
    root = isqrt(q)
    assert root * root != q
    m, d, term = 0, 1, root
    a0, a1, b0, b1 = 0, 1, 1, 0
    while True:
        a0, a1 = a1, term * a1 + a0
        b0, b1 = b1, term * b1 + b0
        if a1 > largest:
            return
        if a1 * a1 - q * b1 * b1 == -1:
            yield a1, b1
        m = term * d - m
        d = (q - m * m) // d
        term = (root + m) // d


def forward():
    excess = height = 0
    square_parts = []
    for s, limit in ((2, 128), (3, 16), (4, 4), (5, 2)):
        k = 1 << s
        for base in range(2, limit + 1, 2):
            q, y = kernel(base, k)
            x = base**k
            assert next(negative_solutions(q, x), None) == (x, y)
            h = (base & -base).bit_length() - 1
            assert base >> h < 5 * ((1 << (2 * k * h + 2 - s)) - 1)
            height += base >= (1 << (3 * h))
            excess += base > (1 << (2 * k - s - 1))
            if y > 1:
                square_parts.append((base, k, q, y))
    assert excess and height and square_parts
    print("beyond width, outside strict height, square parts:", excess, height, square_parts)


def reverse():
    fields = solutions = proper = fourth = 0
    for q in range(9, 4098, 8):
        if any(q % (a * a) == 0 for a in range(3, isqrt(q) + 1, 2)):
            continue
        fields += 1
        rows = list(negative_solutions(q, 1 << 128))
        if q == 17:
            assert rows[:2] == [(4, 1), (268, 65)]
        for index, (x, y) in enumerate(rows):
            solutions += 1
            proper += index > 0
            base = isqrt(isqrt(x))
            if base**4 == x:
                assert index == 0
                fourth += 1
    assert fourth and proper
    print("fields, negative solutions, proper powers, fourth powers:",
          fields, solutions, proper, fourth)


def triangles():
    count = 0
    for m in range(2, 129):
        for n in range(1, m):
            if (m - n) % 2 == 0 or gcd(m, n) > 1:
                continue
            area = m * n * (m * m - n * n)
            assert 3 * isqrt(area // 3)**2 != area
            count += 1
    print("primitive triangle controls:", count)


if __name__ == "__main__":
    forward()
    reverse()
    triangles()
