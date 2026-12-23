"""Small exact checks for a centered two-product progression tag."""

from itertools import combinations, product
from random import Random


P = (1 << 31)-1
UNIT = 1 << 28
CENTER = 5*UNIT
ORIGINAL = 1 << 61
CORRECTED = ORIGINAL-(P << 26)
PACKED = 30*UNIT**2
MASK = (1 << 29)-1
CHUNK = (1 << 21)-1


def exhaust(p):
    """Each independent row at k and each same-position tag pair."""
    points = list(product(range(p), repeat=3))
    seeds = list(product(range(p), repeat=4))
    row_images = []
    tag_images = []
    for x, y, z in points:
        row_images.append([(a+b*x+c*y+d*z) % p for a, b, c, d in seeds])
        tag_images.append([((x+a-CENTER)*(y+b-CENTER)+c*z+d+ORIGINAL) % p
                           for a, b, c, d in seeds])
    for images in (row_images, tag_images):
        for left, right in combinations(images, 2):
            histogram = [0]*(p*p)
            for a, b in zip(left, right):
                histogram[p*a+b] += 1
            assert histogram == [p*p]*(p*p)
    if p > 2:
        assert all((a+c-2*b) % p == 0
                   for a, b, c in zip(tag_images[0], tag_images[1], tag_images[2]))
    print("Field, pairs per map, seeds, hits per output pair",
          p, len(points)*(len(points)-1)//2, len(seeds), p*p)


def fold(value, threshold=P):
    assert 0 <= value < P*P
    raw = (value & P)+(value >> 31)
    assert raw < P+threshold and raw < 1 << 32
    return raw-P if raw >= threshold else raw


def reference(key, coeff):
    x, y, z = key
    a, b, c, d = coeff
    return (x*y+(b-CENTER)*x+(a-CENTER)*y+(a-CENTER)*(b-CENTER)
            +c*z+d+ORIGINAL) % P


def evaluate(key, adjusted, bias):
    x, y, z = key
    a, b, c, d = adjusted
    assert -(1 << 31) <= x+a < 1 << 31
    assert -(1 << 31) <= y+b < 1 << 31
    assert 0 <= c < P and 0 <= z < UNIT
    return (x+a)*(y+b)+(c*z+(bias+d))


def check_key(key, coeff, adjusted):
    a, b, c, d = coeff
    centered = a-CENTER, b-CENTER, c, d
    expected = reference(key, coeff)
    assert fold(evaluate(key, centered, CORRECTED)) == expected
    assert fold(evaluate(key, adjusted, PACKED)) == expected
    if key[2] < 1 << 27:
        assert fold(evaluate(key, centered, ORIGINAL)) == expected


def corners():
    count = 0
    lower = (0, 1, UNIT-1, UNIT, MASK)
    offsets = (0, CENTER-1, CENTER, P-1)
    for bits in (26, 27, 28):
        for key in product(lower, lower, (0, 1, (1 << bits)-1)):
            for coeff in product(offsets, offsets, (0, P-1), (0, (1 << 29)-3, P-1)):
                a, b, c, d = coeff
                check_key(key, coeff, (a-CENTER, b-CENTER, c, (d+(1 << 26)) % P))
                count += 1
    key = (0, 0, UNIT-1)
    coeff = (0, 0, P-1, (1 << 29)-3)
    wide = evaluate(key, (-CENTER, -CENTER, *coeff[2:]), ORIGINAL)
    raw = (wide & P)+(wide >> 31)
    wrapped = raw & ((1 << 32)-1)
    assert raw >= 1 << 32 and wrapped < P and wrapped != reference(key, coeff)
    print("Corner cases, 86-bit pre-fold, sum, wrapped, correct",
          count, wide, raw, wrapped, reference(key, coeff))


def setup():
    rng = Random(20261224115)
    streams = [[0]*16, [P-1]*16, [rng.randrange(P) for _ in range(16)]]
    for offset in (0, 1, CENTER-1, CENTER, P-1-(1 << 26), P-(1 << 26), P-1):
        streams.append([offset, 0, 0, 0]*4)
    positions = {0, 1, (1 << 62)-1}
    for bit in (21, 42, *range(48, 62)):
        positions.update((1 << bit)+delta for delta in (-1, 0, 1))
    count = 0
    for seeds in streams:
        translated = seeds.copy()
        for slot, shift in ((0, -CENTER), (4, -CENTER), (12, 1 << 26)):
            translated[slot] = (translated[slot]+shift) % P
        for k in sorted(positions):
            vector = (1, k & CHUNK, (k >> 21) & CHUNK, k >> 42)
            coeff = []
            adjusted = []
            for start in (0, 4, 8, 12):
                literal = sum(u*v for u, v in zip(vector, seeds[start:start+4]))
                packed = sum(u*v for u, v in zip(vector, translated[start:start+4]))
                coeff.append(literal % P)
                adjusted.append(fold(packed, P-CENTER if start < 8 else P))
            a, b, c, d = coeff
            assert adjusted == [a-CENTER, b-CENTER, c, (d+(1 << 26)) % P]
            q = 1+(k << 24)
            for key in (0, q//2, q-1):
                check_key((key & MASK, (key >> 29) & MASK, key >> 58), coeff, adjusted)
                count += 1
    print("Coefficient streams, k values, canonical controls", len(streams), len(positions), count)


def costs():
    pairs = 2400**2
    assert len({(2+(j << 31)) & P for j in range(4800)}) == 1
    print("Mean upper bound on unequal-pair bucket visits, confirmations",
          pairs*(1/2048+(1-1/2048)/P**2), pairs/P)
    for tag_products, key_adds, setup_adds in ((3, 0, 0), (2, 2, 3), (2, 2, 0)):
        print("Warp products, wide adds, extra 32-bit adds",
              150*tag_products+13*12, 150*tag_products+13*12, 150*key_adds+13*setup_adds)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic assertions")
    for prime in (2, 3):
        exhaust(prime)
    corners()
    setup()
    costs()
