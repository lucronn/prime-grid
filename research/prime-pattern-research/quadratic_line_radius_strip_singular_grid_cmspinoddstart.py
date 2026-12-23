"""Check the odd-center seeds, binary descent and signed ordinary answers."""

from collections import Counter
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmfivebranch import step


def orient(n, residue):
    return n if n % 4 == residue else -n


def direct(center, height):
    bound = 2 * (center << height) ** 2
    triples = set()
    for a in range(1, isqrt(bound) + 1, 2):
        for b in range(1, isqrt((bound - a*a) // 5) + 1, 2):
            rest = bound - a*a - 5*b*b
            z = isqrt(rest // 2)
            if z % 2 and 2*z*z == rest:
                x, w = orient(a, 1), orient(b, 3)
                triples.add(((x+w)//4, (x-w)//2, orient(z, 3 if height == 1 else 1)))
    return triples


def seed_count(center):
    total = 1
    for p in range(3, center + 1, 2):
        if center % p:
            continue
        local = 1
        character = 1 if pow(-5, (p-1)//2, p) == 1 else -1
        while center % p == 0:
            center //= p
            local = p * local + 1 - character
        if p != 5:
            total *= local
    return total


def parent(child, height):
    u, v, z = child
    e = 1 if u % 4 == (1 if height == 2 else 3) else -1
    assert (4*u-v-z) % 8 == 0
    return (e*((4*u-v-z)//8), e*u, (4*u-3*v+z)//4), e


def descend(nodes, height, stats):
    children = set()
    for node in nodes:
        for e in (-1, 1):
            child = step(node, e)
            assert parent(child, height) == (node, e)
            if height == 2:
                stats["wrong sign"] += parent(child, 3) != (node, e)
            stats["edges"] += 1
            children.add(child)
    assert len(children) == 2*len(nodes)
    return children


def audit_addresses(nodes, y, stats):
    bound = 2*y*y
    counts = Counter(2*u+v for u, v, z in nodes if z % 5)
    masks = (1, 3*5*7, 3*5*7*11*13*17)
    expected = [0] * len(masks)
    actual = [0] * len(masks)
    for a in range(1, isqrt(bound) + 1, 2):
        n = bound - a*a
        x = orient(a, 1)
        half_tau = sum(n % d == 0 for d in range(1, isqrt(n) + 1, 2))
        bit = (half_tau % 2) * (n % 5 in (2, 3))
        assert counts[x] % 2 == bit
        stats["labels"] += 1
        stats["marked"] += bit
        stats["negative"] += x < 0
        if bit:
            for i, mask in enumerate(masks):
                if gcd(n, mask) == 1:
                    expected[i] ^= 1 << (((x-1)//4) % 256)
    for u, v, z in nodes:
        if z % 5 == 0:
            continue
        x, w = 2*u+v, 2*u-v
        for i, mask in enumerate(masks):
            if gcd(2*z*z + 5*w*w, mask) == 1:
                actual[i] ^= 1 << (((x-1)//4) % 256)
    for m in range(8, -1, -1):
        assert expected == actual
        stats["bins"] += len(masks) << m
        for masked in actual[1:]:
            stats["omitted strikes"] += (actual[0] ^ masked).bit_count()
        if m:
            width = 1 << (m-1)
            for words in (expected, actual):
                for i, word in enumerate(words):
                    words[i] = (word >> width) ^ (word & ((1 << width) - 1))


def audit_order(nodes, height, stats):
    # Lucas's rule also applies to negative powers via a finite dyadic reduction.
    n = height - 1
    exponents = [(2*u+v-1)//4 for u, v, z in nodes]
    for degree in range(n+1):
        coefficient = sum((x & degree) == degree for x in exponents) % 2
        assert coefficient == (degree == n and n % 3 != 1)
        stats["coefficients"] += 1


def replay(centers, seed_range):
    stats = Counter()
    for center in seed_range:
        count = seed_count(center)
        assert count % 2 and count == len(direct(center, 1))
        stats["seed shells"] += 1
        stats["seeds"] += count
        stats["scaled seed losses"] += count - 1
    for center in centers:
        nodes = direct(center, 1)
        for height in range(1, (512//center).bit_length()):
            y = center << height
            if height > 1:
                nodes = descend(nodes, height, stats)
                assert nodes == direct(center, height)
            assert len(nodes) == seed_count(center) << (height-1)
            stats["shells"] += 1
            stats["triples"] += len(nodes)
            audit_order(nodes, height, stats)
            audit_addresses(nodes, y, stats)
    print(dict(stats))


if __name__ == "__main__":
    replay((1, 3, 5, 7, 9, 11), range(1, 50, 2))
    replay((13, 15, 17, 21, 23, 25, 27, 35, 49), range(51, 126, 2))
