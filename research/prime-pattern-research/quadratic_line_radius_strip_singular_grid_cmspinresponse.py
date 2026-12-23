"""All-mask checks of the two response bits using direct palindrome spins."""

from collections import Counter
from itertools import product

from quadratic_line_radius_strip_singular_grid_cmspinprefix import signed_log


def test_mask(logs, r, parity, mask, stats):
    size = 1 << r
    gradient = ((mask & parity) ^ (mask << 1) ^ (mask >> 1)) & (size-1)
    special = gradient in (0, parity)
    slope = int(gradient == parity)
    constant = (logs[mask]-logs[0]) % 8
    if special:
        stats["exceptional"] += 1
        first = mask & 1
        pattern = first, first ^ slope, 0
        assert all((mask >> i) & 1 == pattern[i % 3] for i in range(r))
        edges = (mask ^ (mask >> 1) ^ (-slope)) & ((size >> 1)-1)
        assert edges & 7 in (2, 4, 6)
        linear = 0
        for i in range(r):
            point = 1 << i
            response = logs[point ^ mask]-logs[point]-constant
            value = (response-2*slope*(logs[point]-logs[0])) % 8
            assert value in (0, 4)
            linear |= (value//4) << i

    signed = [0]*4
    counts = [0]*64
    for w, y in enumerate(logs):
        response = (logs[w ^ mask]-y) % 8
        counts[8*y+response] += 1
        bit = (w & gradient).bit_count() % 2
        assert (response-constant) % 4 == 2*bit
        if special:
            bit = ((w & linear).bit_count()+(w & (w >> 1) & edges).bit_count()) % 2
            assert (response-constant-2*slope*(y-logs[0])) % 8 == 4*bit
        signed[y % 4] += 1-2*bit
    a, b, c, d = signed
    even_bound = size >> ((r-1)//3) if special else 0
    assert max(abs(a+b+c+d), abs(a-b+c-d)) <= even_bound
    assert (a-c)**2+(b-d)**2 <= size*size >> (r//2)
    stats["mask cases"] += 1
    stats["Fourier coefficients"] += 4

    for y in range(4):
        row = [counts[8*y+j]+counts[8*y+32+j] for j in range(8)]
        excess = 4*(2*max(row)-sum(row))-2*even_bound
        assert max(0, excess)**2 <= 4*size*size >> (r//2)
        if special:
            assert sum(value > 0 for value in row) <= 2
        for j, value in enumerate(row):
            # Exactly four order-eight characters, each bounded by 2^(-(r-2)/2).
            gap = 8*counts[8*y+j]-4*value
            assert gap*gap <= 64*size
        stats["two-bit targets"] += 1
        stats["three-bit targets"] += 2
    return special


def check(r, suffix, stats):
    size = 1 << r
    logs = [signed_log(tuple((w >> i) & 1 for i in range(r))+suffix)
            for w in range(size)]
    parity = size-1 if suffix else (size >> 1)-1
    assert all((y-logs[0]) % 2 == (w & parity).bit_count() % 2
               for w, y in enumerate(logs))
    if not suffix:
        assert (logs[-1]-logs[0]) % 2 != r % 2
        stats["terminal exceptions"] += 1
    assert all((logs[w ^ 0]-y) % 8 == 0 for w, y in enumerate(logs))
    special = sum(test_mask(logs, r, parity, mask, stats) for mask in range(1, size))
    assert special
    stats["spins"] += size
    stats["word-mask pairs"] += size*(size-1)


if __name__ == "__main__":
    for lengths in ((4, 5, 6), (7, 8)):
        sample = Counter()
        for length in lengths:
            for fixed in range(3):
                for bits in product((0, 1), repeat=fixed):
                    check(length, bits, sample)
        print(lengths, dict(sample))
    height = 166490646
    for fixed in (0, 128):
        free = height-fixed
        for depth in (2, height//3-5000):
            assert free-3*depth >= 14872
            assert (free-1)//3 >= (free//2)//2 > 7438
