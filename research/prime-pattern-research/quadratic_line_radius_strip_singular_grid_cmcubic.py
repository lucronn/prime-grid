"""Cubic trace of all outer weights, using only short control arrays."""
from collections import Counter
from math import lcm, prod

from quadratic_line_radius_strip_singular_grid_cmrootcut import rational

START = 332192845
ALT = 332981293


def factors(n):
    result = {}
    p = 2
    while p*p <= n:
        while n % p == 0:
            result[p] = result.get(p, 0)+1
            n //= p
        p += 1
    if n > 1:
        result[n] = 1
    return result


def order(n):
    length = prod((p-1)*p**(a-1) for p, a in factors(n).items())
    for p in factors(length):
        while length % p == 0 and pow(2, length//p, n) == 1:
            length //= p
    return length


def rot(x, k, n):
    k %= n
    return ((x << k) & ((1 << n)-1)) | (x >> (n-k))


def field(n):
    # Undo the doubling of U exponents after each binary squaring.
    shift = 1
    b, c = 1, 0
    for j in range(1, 6*order(n)+1):
        shift = shift*((n+1)//2) % n
        b, c = rot(c, shift, n), b ^ c
        if shift == 1 and (b, c) == (1, 0):
            return j
    raise ValueError(n)


def census():
    assert START % 24 == 13
    multiples = prod((1 << j)-1 for j in range(29, 129))
    candidates = [n for n in range(START, START+1000001, 24)
                  if multiples % n == 0 and order(n) <= 128]
    assert candidates == [ALT]
    for n, witness in ((START, 185), (ALT, 1429), (((1 << 30)-1)//3, 331)):
        m = order(n)
        length = field(witness)
        assert n % witness == 0 and lcm(m, length) == 6*m
        print("n, factors, order, witness and degree, period",
              n, factors(n), m, witness, length, 6*m)
        e = (n-1)//2-24
        prefix = 1180672+7
        cache = (4*m+1)*((n+7)//8)
        print("bands, zero updates, cache bytes, prefix+cache+suffix passes",
              e-1, e-29-prefix, cache, prefix+4*m+28)


def by_t(state, n):
    a, b, c = state
    return rot(c, 1, n), a ^ c, b


def by_one_plus_t(state, n):
    return tuple(x ^ y for x, y in zip(state, by_t(state, n)))


def square(state, n):
    # Physical exponents for the independent small comparison.
    def double(x):
        return sum(((x >> j) & 1) << (2*j % n) for j in range(n))
    a, b, c = map(double, state)
    return a, rot(c, 1, n), b ^ c


def advance(state, digit_h, digit_g, n):
    a, b, c = square(state, n)
    if digit_h:
        a, b, c = b, c, rot(a, -1, n)
        a ^= c
    return by_one_plus_t((a, b, c), n) if digit_g else (a, b, c)


def small(n, width, targets=None):
    stats = Counter()
    inv = 1 << (n-1)
    for target in range(width) if targets is None else targets:
        state = (1, inv, inv)
        size = width
        while size > 2:
            size //= 2
            period = width//size
            high, low = divmod(target, size)
            extra, residue = divmod(n, size)
            state = advance(state, high % 2, extra % 2, n)
            table = {}
            row = state
            for correction in range(5):
                table[0, correction] = row[0]
                table[1, correction] = by_t(row, n)[0]
                row = by_one_plus_t(row, n)
            for band in ((0, 1) if size == 2 else (1,)):
                for i in range(size):
                    t, x = divmod(n*i, size)
                    delta = int(x > low)
                    for carry in (0, 1):
                        s = band+(2*x+residue)//size+carry
                        exponent = 2*t+extra+s
                        index = (target-n*i)//size
                        assert exponent == ((2*i+1)*n+band*size)//size+carry
                        expected = rational(n, exponent, index, period)
                        if exponent >= period:
                            assert expected == 0
                            stats["vanishing"] += 1
                            continue
                        mask = 1 << (-t % n)
                        degree = t+delta+exponent
                        assert degree <= 3*n+1
                        correction = int(high <= degree-3*n)
                        value = int(bool(table[delta, s] & mask)) ^ correction
                        assert value == expected
                        stats["queried"] += 1
                        stats["one"] += value
                        stats["omitted polynomial"] += correction
                        stats["prefix"] += band == 0
    if targets is not None:
        assert stats["omitted polynomial"] > 0
    print("Small", n, width, dict(stats))


def orbit_control(n):
    m = order(n)
    state = (3, 5, 9)
    rows = []
    shift = 1
    for j in range(6*m):
        def undo(x):
            return sum(((x >> i) & 1) << (i*shift % n) for i in range(n))
        rows.append(tuple(map(undo, state)))
        state = square(state, n)
        shift = shift*((n+1)//2) % n
    assert state == (3, 5, 9)
    cache = [row[2] for row in rows[:4*m]]
    for j in range(4*m, 6*m):
        cache.append(cache[j-m] ^ cache[j-3*m] ^ cache[j-4*m])
    for j, row in enumerate(rows):
        assert row == (3, cache[j] ^ cache[(j+1) % (6*m)], cache[j])
    return len(rows)


def random_access(n):
    period = field(n)
    length = 2*period+12
    target = ((1 << length)-1)//11
    inv = 1 << (n-1)
    state = (1, inv, inv)
    failures = 0
    for j in range(1, length):
        h = target >> (length-j)
        g = n >> (length-j)
        state = advance(state, h & 1, g & 1, n)
        if j not in (period+1, 2*period, length-2, length-1):
            continue
        for steps in (period, order(n)):
            modulus = (1 << steps)-1
            a = (h-(1 << j)) % modulus
            b = (g-(1 << j)) % modulus
            result = (1, 0, 0)
            for k in reversed(range(steps)):
                result = advance(result, (a >> k) & 1, (b >> k) & 1, n)
            if steps == period:
                assert result == state
            else:
                failures += result != state
    return failures


if __name__ == "__main__":
    census()
    for n in (5, 7, 9, 11, 13, 21):
        small(n, 64 if n < 10 else 128)
        size = 1 << n.bit_length()
        small(n, 2*size*size, (0, size, 2*size))
    print("Orbit triples", sum(orbit_control(n) for n in range(5, 32, 2)))
    errors = sum(random_access(n) for n in range(5, 32, 2))
    assert errors > 0
    print("Shortened exponent errors", errors)
