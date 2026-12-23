"""Small exact controls for the full binary Gaussian relation."""

from math import gcd, isqrt, prod


def geometry(e, width, odd_bits):
    b = e + 3 - odd_bits - 40
    a = e // 2 - width - 20
    return a, b, a + b + 1


def prices():
    a, b, s = geometry(166096404, 8094518, 7000000)
    assert (a, b, s) == (74953664, 159096367, 234050032)
    assert min(4 * a - s - 2, 2 * b - s) >= 1000000
    assert 8094518 - 7000000 - 1000000 == 94518
    assert 6048103 + 332192809 - 127096404 - 156025032 - 48402916 < 7000000
    assert (3 * 88) ** 512 * 2**128 < 512**512
    assert 94518 - 2 - 122 - 2 > 94380


def norm(a, b, r, t):
    x = (t * t << (2 * a - 1)) - 1
    y = (t << a) + (r << b)
    return x, y, x * x + y * y


def odd_root(a, b, r, target, modulus, radical):
    root = 2 * pow(2, -a, radical) % radical
    precision = radical
    while precision != modulus:
        precision = gcd(modulus, precision**2)
        _, _, value = norm(a, b, r, root)
        derivative = (root**3 << (4 * a)) + (r << (a + b + 1))
        root = (root - (value - target) * pow(derivative, -1, precision)) % precision
    return root


def board(width, modulus, k):
    e = 320
    wheel = (5, 7, 11, 13, 17, 19)
    a, b, s = geometry(e, width, 6)
    m = 2
    assert min(4 * a - s - 2, 2 * b - s) >= m
    step = prod(wheel) << s
    v = ((1 << (2 * e)) + step - 1) // step
    while v % 2 == 0 or step * v % 3 != 1:
        v += 1
    h = step * v
    assert h - (1 << (2 * e)) < 1 << (2 * e - 26)
    last = 16259998
    target = 1 + h * k
    bottom = target - (h >> 19) if k == last else target
    start = (isqrt(bottom - 1) >> b) + 1
    r = start + ((-2 * pow(2, -b, modulus) - start) % modulus)
    while r % 6 != 1:
        r += modulus
    assert 0 <= r - start < 6 * modulus
    radical = prod(p for p in wheel if modulus % p == 0)
    root = odd_root(a, b, r, target, modulus, radical)
    stride = 1 << (s + m)
    obstruction = (r * r << (2 * b - 1)) - 1
    matched = []
    wrong_binary = wrong_odd = imprimitive = 0
    for t in range(1, 1 << width):
        x, y, value = norm(a, b, r, t)
        assert 1 + h <= value <= 1 + last * h
        assert 0 < abs(value - target) << 18 < h
        assert (value < target) == (k == last)
        assert gcd(x, y) == gcd(t + (r << (b - a)), obstruction)
        assert (value - 1) % (1 << s) == 0
        binary = (r * t - (h >> s) * k) % (1 << m) == 0
        assert binary == ((value - target) % stride == 0)
        in_branch = (t - root) % radical == 0
        odd = (t - root) % modulus == 0
        assert odd == (in_branch and (value - target) % modulus == 0)
        if t % 3:
            continue
        assert value % 3 == 2
        wrong_binary += odd and not binary
        wrong_odd += binary and (value - target) % modulus != 0
        if not (odd and binary and gcd(value, prod(wheel)) == 1):
            continue
        if gcd(x, y) != 1:
            imprimitive += 1
            continue
        matched.append((x, y))
    assert matched and wrong_odd and wrong_binary
    for i, (x, _) in enumerate(matched):
        for j, (_, y) in enumerate(matched):
            value = x * x + y * y
            full = (value - target) % (3 * modulus * stride) == 0
            assert full == (i == j)
            assert (full and gcd(x, y) == 1) == (i == j)
    print(width, modulus, k, len(matched), wrong_binary, wrong_odd, imprimitive)


def labels(lo, hi):
    tested = primes = ordinary_errors = primitive_errors = 0
    for n in range(lo, hi):
        if n % 24 != 17:
            continue
        proper = [d for d in range(1, isqrt(n) + 1) if n % d == 0]
        ordinary = primitive = 0
        for y in range(2, isqrt(n) + 1, 2):
            x = isqrt(n - y * y)
            if x * x + y * y == n:
                ordinary ^= 1
                primitive ^= gcd(x, y) == 1
        assert ordinary == len(proper) % 2
        assert primitive == sum(gcd(d, n // d) == 1 for d in proper) % 2
        prime = len(proper) == 1
        tested += 1
        primes += prime
        ordinary_errors += ordinary != prime
        primitive_errors += primitive != prime
    print(lo, hi, tested, primes, ordinary_errors, primitive_errors)


if __name__ == "__main__":
    prices()
    for parameters in ((10, 5, 1), (11, 25, 4), (12, 35, 64),
                       (14, 49, 16259998), (15, 55, 1)):
        board(*parameters)
    labels(1, 4096)
    labels(4096, 12288)
