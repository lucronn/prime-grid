"""Small complete controls for unit rotation of a coupled norm row."""

from collections import Counter, defaultdict
from math import isqrt


def root_table(d):
    modulus = 1 << d
    roots = {}
    for y in range(0, modulus, 2):
        valid = [x for x in range(1, modulus, 4)
                 if (x*x-2*y*y+modulus-1) % (2*modulus) == 0]
        assert len(valid) == 1
        roots[y] = valid[0]
    return roots


def unit(j):
    a, b = 1, 0
    for _ in range(abs(j)):
        a, b = 3*a+4*b, 2*a+3*b
    return a, b if j >= 0 else -b


def orbit(d):
    roots = root_table(d)
    modulus = 1 << d
    base = 1 + modulus//2
    x, y = base, 0
    positions = {}
    for j in range(modulus//2):
        assert y not in positions and roots[y] == x
        positions[y] = j
        x, y = (-3*x-4*y) % modulus, (-2*x-3*y) % modulus
    assert (x, y) == (base, 0) and positions.keys() == roots.keys()
    checks = 0
    for t in range(2, d+1):
        period = 1 << (t-1)
        counts = Counter()
        for y, phase in positions.items():
            j = (-phase) % period
            counts[min(j, period-j)] += 1
            a, b = unit(j)
            assert (b*roots[y]+a*y) % (2*period) == 0
            checks += 1
        copies = 1 << (d-t)
        expected = Counter({0: copies, period//2: copies})
        for distance in range(1, period//2):
            expected[distance] = 2*copies
        assert counts == expected
    return checks


def prime(n):
    return n >= 2 and all(n % p for p in range(2, isqrt(n)+1))


def compare(k, d):
    height, modulus = 1 << k, 1 << d
    representations = defaultdict(set)
    stats = Counter()
    for y in range(2, height, 2):
        radius = isqrt(2*y*y)
        for x in range(1-4*((radius+1)//4), radius+1, 4):
            n = 2*y*y-x*x
            if n % (2*modulus) == modulus-1:
                representations[n].add((x, y))
    units = [(j, *unit(j)) for j in range(-k-2, k+3)]
    for n, pairs in representations.items():
        is_prime = prime(n)
        for x, y in pairs:
            if y < height//4 or y % 3 == 0:
                continue
            images = set()
            for j, a, b in units:
                yy = b*x+a*y
                xx = a*x+2*b*y
                assert yy > 0 and 2*yy*yy-xx*xx == n
                if j % 2:
                    assert xx % 4 == 3 and (yy % 3 == 0) == (x % 3 == 0)
                    xx = -xx
                    stats["sign corrections"] += 1
                assert xx % 4 == 1 and yy % 2 == 0
                if x % 3:
                    assert xx % 3 and yy % 3
                if yy < height:
                    assert (xx, yy) in pairs and abs(j) < k+2
                    images.add((xx, yy))
            if not x % 3:
                stats["omitted"] += 1
            elif is_prime:
                assert images == pairs
                stats["prime slots"] += 1
                stats["prime slots with another height"] += len(images) > 1
            else:
                stats["incomplete composite orbits"] += images != pairs
    return stats


def main():
    h = 55_745_323
    k = 166_490_646
    assert (1 << 70) + k + 4 < 1 << 71
    assert 521 * ((1 << 70) + k + 4) < 1 << 81
    assert 72-h == -55_745_251 and 82-h == -55_745_241
    for widths in (((6, 4), (7, 6)), ((8, 6), (9, 6))):
        stats = sum((compare(k, d) for k, d in widths), Counter())
        print("Widths and signed checks", widths, dict(stats))
        assert stats["prime slots with another height"] and stats["incomplete composite orbits"]
    print("Center and precision checks", sum(orbit(d) for d in (4, 6, 8, 10)))


if __name__ == "__main__":
    main()
