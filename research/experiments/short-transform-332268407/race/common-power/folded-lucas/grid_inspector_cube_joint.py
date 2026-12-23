"""Two periodic coordinates and a parity bit for simultaneous quartic counts."""

import resource
from collections import Counter
from itertools import product
from math import gcd, isqrt, prod
from time import process_time

from flint import arb, ctx, fmpz, nmod_mat

from grid_inspector_union import ARCHIVE, VARIABLE


def sizes():
    k = sum(ARCHIVE)
    # 1 - sum 2^-s < B / 2^k < 1.
    assert 4 * (2 ** min(ARCHIVE) - len(ARCHIVE)) ** 2 > 3 * 4 ** min(ARCHIVE)
    radius_low = 3 + 2 * k
    radius_high = 4 + 2 * (k + prod(VARIABLE).bit_length())
    assert radius_low == 166_096_407 and radius_high == 166_218_458
    top = 2 * radius_high + 1
    assert top < 332_436_925
    # A universal divisor estimate for differences and for the two periods.
    x = arb(2) ** 26
    first = 6 + 5760 * (x / 30030 + x.log()) / (26 * arb(2).log())
    assert prod(p - 1 for p in (2, 3, 5, 7, 11, 13)) == 5760
    assert first < 720_013
    assert 3**26 < 37_877 * 2**26 and 39**26 < 2 * 38**26
    limit = arb(332_436_925) / 26 + first + 5 * 37_877
    assert limit < 13_696_000
    # Among aR/2 entries, fewer than aR/10 meet another shifted copy.
    assert 27 + 13_696_000 + 4 < radius_low
    # E1 E2 <= a^4 R^2 tau(R²-1), edges >= 2aR/5.
    assert 16 * 2**3 > 5**3
    exponent = radius_low - 13_696_000 - 27 - 4
    assert exponent == 152_400_376
    print(
        "Radius bits, divisor cap, rank exponent",
        radius_low,
        radius_high,
        limit.str(13),
        exponent,
    )


def lists(radius):
    m, h = radius - 1, radius + 1
    assert radius % 2 == 0 and gcd(m, h) == 1
    left = [Counter(), Counter()]
    right = [[], []]
    for u in range(-radius // 2, radius // 2):
        x = u + 4 * u * u
        left[u % 2][x % m, x % h] += 1
    for v in range(1, radius + 1):
        right[v % 2].append((v * v % m, v * v % h))
    return left, right


def paired(radii, weights):
    radius = max(radii)
    m, h = radius - 1, radius + 1
    left, right = lists(radius)
    answer = 0
    for lane in range(2):
        shifted = Counter()
        for n, w in zip(radii, weights, strict=True):
            if w:
                t = n * n
                for x, y in right[lane]:
                    shifted[(t - x) % m, (t - y) % h] += w
        answer += sum(w * left[lane][z] for z, w in shifted.items())
    return answer


def direct(n):
    values = (n * n - u - 4 * u * u for u in range(-n // 2, n // 2))
    return sum(isqrt(y) ** 2 == y for y in values)


def checked_rank(entries, m, h, p):
    rows, cols = Counter(), Counter()
    mat = nmod_mat(m, h, p)
    for (x, y), weight in entries.items():
        if weight % p:
            mat[x, y] = weight % p
            rows[x] += 1
            cols[y] += 1
    rank = mat.rank()
    energy = prod(sum(v * v for v in side.values()) for side in (rows, cols))
    assert rank * energy >= sum(rows.values()) ** 3
    return rank


def controls():
    ranks = {}
    for radius in (16, 32, 64):
        m, h = radius - 1, radius + 1
        left, right = lists(radius)
        for p in (2, 3, 17):
            pair = []
            for lane in range(2):
                for a in (left[lane], Counter(right[lane])):
                    assert len(a) == radius // 2
                    pair.append(checked_rank(a, m, h, p))
                shifted = Counter()
                for n in range(2, radius + 1, 2):
                    for x, y in right[lane]:
                        shifted[(n * n - x) % m, (n * n - y) % h] += n // 2
                assert checked_rank(shifted, m, h, p) > 0
            ranks[radius, p] = pair
    print("Ranks at 64 for 2,3,17", [ranks[64, p] for p in (2, 3, 17)])
    radii = [4, 8, 12, 16, 20]
    counts = [direct(n) for n in radii]
    for weights in product((-1, 0, 1), repeat=len(radii)):
        assert paired(radii, weights) == sum(
            w * c for w, c in zip(weights, counts, strict=True)
        )
    print("Signed batches checked", 3 ** len(radii))
    for limit in (64, 256, 1024):
        radii = list(range(2, limit + 1, 2))
        weights = [(17 * i + 3) % 11 - 5 for i in range(len(radii))]
        start = process_time()
        got = paired(radii, weights)
        joint = process_time() - start
        counts = [direct(n) for n in radii]
        separate = process_time() - start - joint
        assert got == sum(w * c for w, c in zip(weights, counts, strict=True))
        assert all(
            (c == 1) == bool(fmpz(1 + 16 * n * n).is_prime())
            for n, c in zip(radii, counts, strict=True)
        )
        print(
            "R, labels, sum, shared and separate ms",
            limit,
            len(radii),
            got,
            round(1000 * joint, 3),
            round(1000 * separate, 3),
        )


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (4, 5))
    ctx.threads = 1
    ctx.prec = 128
    sizes()
    controls()
