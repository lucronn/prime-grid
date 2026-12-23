"""Exact parity inventory and shared-axis shallow screen for r=15."""

from math import gcd, log2, prod

import numpy as np

from gfn_discovery_odd_supply import intervals, primes, roots, vector_power


TRIAL = primes(65536)
H = (1 << 17) * 29


def progression(step, limit):
    # All terms exceed sqrt(limit). Mark composites via the multiplier j.
    size = (limit - 1) // step + 1
    live = bytearray(b"\1") * size
    for p in TRIAL[1:]:
        if p*p > limit:
            break
        start = (-pow(step, -1, p)) % p
        live[start::p] = bytes(len(range(start, size, p)))
    return [1 + step*j for j in range(1, size) if live[j]]


def guard(v, k, u):
    n = 1 << (k - 17)
    b = u*n
    t = 2*b % 15
    min_radix = v**n << (b // 15)
    exponent = 16 + 2*b//15 - 2*(b//15)
    return (14+t) * (min_radix + 2*(H+2))**2 << exponent


def stock():
    fields = [p for p in progression(1 << 18, 1103626241)
              if p % 3 == 2 and (p % 5 == 4 or (p % 5 == 1 and pow(2, (p-1)//5, p) == 1))]
    q = prod(fields[-12:])
    print("stock, fields, bits", len(fields), fields[-12:], log2(q))
    for k in [19, 20]:
        raw = 0
        for u, start, stop in intervals(k, 15, 333192839):
            low, high = start, stop
            while low < high:
                middle = (low + high) // 2
                if 100 * guard(middle, k, u) < 99 * q:
                    low = middle + 1
                else:
                    high = middle
            assert 100 * guard(low - 1, k, u) < 99 * q <= 100 * guard(low, k, u)
            raw += low - start
            print("k, u, first, last, raw", k, u, start, low-1, low-start)
            if (k, u) == (19, 2):
                assert start <= 2176510**2 < 2234380**2 < low
        print("raw total", k, raw)
    return q


def replay(rows, seeds, marked, inverse_side):
    q = (25 << 78) + 1
    assert pow(3, (q-1)//2, q) == q-1
    radix = 1 << 87
    inverse = pow(radix, -1, q)
    costs = 0

    def mul(a, b):
        nonlocal costs
        costs += 1
        return a * b * inverse % q

    def squares(z, n):
        for _ in range(n):
            z = mul(z, z)
        return z

    encoded = {}
    reduced = 0
    for p in seeds:
        if inverse_side:
            u = -radix * pow(q, -1, p) % p
            z, rem = divmod(radix + u*q, p)
            assert not rem
            reduced += z >= q
            z %= q
            cube = mul(mul(z, z), z)
            z = mul(squares(cube, 2), cube)
        else:
            assert p**5 < radix
            z = mul(p**5, radix**2 % q)
            z = mul(mul(z, z), z)
        encoded[p] = squares(z, 19)
    if inverse_side:
        first = encoded
    else:
        scale = -squares(mul(1 << 64, radix**2 % q), 14) % q
        first = {p: mul(encoded[p], scale) for p in marked}
    cache = {}
    for row in rows:
        z = first[row[0]]
        for i in range(1, len(row)):
            prefix = row[:i+1]
            if prefix not in cache:
                cache[prefix] = mul(z, encoded[row[i]])
            z = cache[prefix]
        direct = pow(prod(row), -(15 << 19), q) if inverse_side else -pow(4 * prod(row)**15, 1 << 19, q)
        assert z == radix * direct % q
    print("reduced, cached, calls", reduced, len(cache), costs)


def axes():
    first, last = 2176510, 2234380
    remainder = list(range(first, last+1))
    factors = [[] for _ in remainder]
    for p in TRIAL:
        if p > 6000:
            break
        for i in range((-first) % p, len(factors), p):
            while remainder[i] % p == 0:
                factors[i].append(p)
                remainder[i] //= p
    parity = {p: i % 2 for i, p in enumerate(TRIAL)}
    tables = [{}, {}]
    for i, row in enumerate(factors):
        if remainder[i] != 1 or 3 in row or row[-1] <= 31:
            continue
        signature = tuple(p for p in row if p > 31)
        side = parity[signature[0]]
        if len(set(signature)) == len(signature) and all(parity[p] == side for p in signature):
            tables[side].setdefault(signature, (row[-1], first+i, tuple(row)))
    result = []
    for side, table in enumerate(tables):
        selected = sorted(table.values())[:2800]
        assert len(selected) == 2800
        keys = np.array([n for _, n, _ in selected], dtype=np.uint64)
        rows = [row for _, _, row in selected]
        assert all(prod(row) == n for row, n in zip(rows, keys.tolist()))
        seeds = set().union(*rows)
        marked = {row[0] for row in rows}
        edges = {row[:i] for row in rows for i in range(2, len(row)+1)}
        print("available, extrema, seeds, largest, marked, edges",
              len(table), keys.min(), keys.max(), len(seeds), max(seeds), len(marked), len(edges))
        replay(rows, seeds, marked, side)
        result.append(keys)
    return result


def screen():
    q = stock()
    x, y = axes()
    print("max guard/Q", guard(int(x.max())*int(y.max()), 19, 2) / q)
    live = [(1 << len(y)) - 1] * len(x)
    diagonal = np.ones(len(x), dtype=bool)
    counts = {g: [0, 0] for g in (1, 3, 5, 15)}
    survival = 1
    power = 15 << 19
    for p in progression(1 << 20, 2**32 - 1):
        g = gcd(15, (p-1) >> 20)
        counts[g][0] += 1
        direct = vector_power(x*y % p, 15, p) * 4 % p
        diagonal &= vector_power(direct, 1 << 19, p) != p-1
        hits = roots(p, 19, 15)
        if not hits:
            continue
        counts[g][1] += 1
        survival *= 1 - hits/p
        left = vector_power(x, power, p) * pow(4, 1 << 19, p) % p
        right = p - vector_power(y, -power % (p-1), p)
        positions = {}
        for i, value in enumerate(right.tolist()):
            if value != p:
                positions[value] = positions.get(value, 0) | (1 << i)
        for i, value in enumerate(left.tolist()):
            live[i] &= ~positions.get(value, 0)
    assert [bool(mask & (1 << i)) for i, mask in enumerate(live)] == diagonal.tolist()
    total = sum(v.bit_count() for v in live)
    print("counts, local product, live, diagonal, diagnostic",
          counts, survival, total, int(diagonal.sum()), total * .9 * 32 / (80 + log2(13)))


if __name__ == "__main__":
    screen()
