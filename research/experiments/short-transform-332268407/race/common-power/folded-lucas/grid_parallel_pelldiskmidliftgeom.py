"""Check the odd-coordinate affine bands and their surviving exact carries."""

from math import gcd

from grid_parallel_pelldiskmidnine import Q, literal


def g(u):
    return u * (16 * u + 11)


def h(v):
    return v * (2 * v + 1)


def target(q):
    t = 1 << (q // 2)
    ell = next(i for i in range(1, 10, 2) if (t * t - 4 * i * t - 2) % 5 == 0)
    n = 1 + (t * t - 4 * ell * t + 5 * ell * ell - 2) // 5 * t * t
    assert n % 64 == 1
    return (n - 129) // 64


def collision(size, slope, u, v, other):
    """Check the primitive direction and the auxiliary inverse-square constraint."""
    du, dv = (u - other[0]) // size, (v - other[1]) // size
    scale = gcd(du, dv)
    a, b = du // scale, dv // scale
    assert a > 0 and a % 2 and b % 2
    assert (a * slope - b) % (2 * size) == 0
    x, y = 32 * u + 11, 4 * v + 1
    w, rem = divmod(x - 16 * size * du, b)
    assert not rem and w % 2 and y - 2 * size * dv == -a * w
    length = 8 * a * a + b * b
    norm = x * x + 8 * y * y
    assert norm == length * (w * w + 32 * size**2 * scale**2)
    assert (norm - length * w * w) % (32 * size**2) == 0


def insert(pivots, row):
    """Eliminate a sparse binary row indexed by exact integer carries."""
    while row:
        pivot = min(row)
        if pivot not in pivots:
            pivots[pivot] = row
            break
        row ^= pivots[pivot]


def reduced(q):
    r = (2 * q - 13) // 3
    size = 1 << r
    modulus = 4 * size
    width = (1 << (q - 5)) // size
    assert width**2 == 8 * size
    index = target(q)
    low = {h(v) % size: v for v in range(size)}
    slopes = set()
    pivots = {}
    rows = set()
    occupied = collided = nonzero = marked = hits = 0
    for a in range(size):
        b = low[(index - g(a)) % size]
        inverse = pow(4 * b + 1 + 2 * size, -1, modulus)
        slope = -(32 * a + 11) * inverse % modulus
        assert slope % 4 == 1 and slope not in slopes
        slopes.add(slope)
        offset = (index - g(a) - h(b)) // size * inverse % modulus
        previous = {}
        row = set()
        repeated = False
        for i in range(-width // 2, width // 2):
            j = (offset + slope * i + 2 * width) % modulus - 2 * width
            if j >= 2 * width:
                continue
            u, v = a + size * i, b + size * j
            carry, rem = divmod(g(u) + h(v) - index, size * modulus)
            assert not rem
            if carry in previous:
                repeated = True
                collision(size, slope, u, v, previous[carry])
            previous[carry] = u, v
            row.symmetric_difference_update((carry,))
            hits += 1
            if q <= 20:
                rows.add((u, v))
        occupied += bool(previous)
        collided += repeated
        nonzero += bool(row)
        marked ^= int(0 in row)
        insert(pivots, row)
    assert 7 * occupied > 5 * size
    if q <= 20:
        # Independent inversion over the actual rectangle at the full modulus.
        bound = 1 << (q - 6)
        lookup = {h(v) % (size * modulus): v for v in range(-4 * bound, 4 * bound)}
        expected = set()
        for u in range(-bound, bound):
            residue = (index - g(u)) % (size * modulus)
            if residue in lookup:
                expected.add((u, lookup[residue]))
        assert rows == expected
        assert marked == literal(64 * index + 129)[0]
    print(q, size, hits, occupied, collided, nonzero, len(pivots), marked)


def auxiliary():
    """Compare the second lattice split with direct modular inverses on small boxes."""
    cases = total = 0
    for root in (8, 16, 32):
        size = root**2
        width = root**3
        for n in (1, 17, 65, 577):
            direct = set()
            for w in range(1, width, 2):
                length = n * pow(w * w, -1, size**2) % (size**2)
                if length < width:
                    direct.add((w, length))
            split = set()
            slopes = []
            for a in range(1, size, 2):
                inverse = pow(a * a, -1, size)
                b = n * inverse % size
                slope = -2 * a * b * inverse % size
                slopes.append(slope)
                shift = (n - a * a * b) // size * inverse % size
                for i in range(root):
                    j = (slope * i + shift) % size
                    if j < root:
                        split.add((a + size * i, b + size * j))
            assert direct == split
            assert sorted(slopes) == sorted(list(range(2, size, 4)) * 2)
            cases += 1
            total += len(split)
    print("Secondary splits, hits", cases, total)


def prize():
    r, rem = divmod(2 * Q - 13, 3)
    assert not rem and r % 9 == 0
    assert 2 * (Q - 5 - r) == r + 3
    assert 4 + r // 18 + r // 3 + 1 < 2 * r // 3
    loss = r // 9 - 144
    assert loss > 5
    rank = r - 2 - 5 * (1 << 19) - (2 * Q + 18) // 19
    assert rank > 90_000_000
    print(
        "Band bits, modulus bits, collision loss exponent, rank exponent",
        r,
        2 * r + 2,
        loss,
        rank,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    print("q, bands, hits, occupied, collisions, nonzero, rank, parity")
    for q in (14, 20, 26):
        reduced(q)
    auxiliary()
    prize()
