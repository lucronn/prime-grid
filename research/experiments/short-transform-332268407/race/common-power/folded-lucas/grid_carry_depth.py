"""Exact depth shifts for sphere classes and the sharp moment-prefix tradeoff."""
from math import isqrt
from pathlib import Path
from time import process_time

from flint import ctx
import numpy as np

from grid_sphere_order import form_bound
from grid_sphere_sections import TARGET, residues

SIZE = 1 << 28


def steps(size, depth):
    """The shifts remove the high set bits of size-1-depth, one by one."""
    gap = size-1-depth
    shift = 0
    yield shift, gap+1
    for j in reversed(range(gap.bit_length())):
        if gap >> j & 1:
            shift += 1 << j
            yield shift, gap-shift+1


def short_instance(width):
    q = 1 << (width-1).bit_length()
    m = q-width
    if width <= 2*m+1 and 2*m+1 >= q.bit_length()+1:
        return q, m
    return 2*q, 2*q-width


def controls():
    lifted = flips = groups = 0
    for q in (8, 16, 32, 64, 128):
        low = dict(residues(q, range(q)))
        high = dict(residues(2*q, range(q, 2*q)))
        for width in range(1, q):
            m = q-width
            if 2*m+1 < q.bit_length()+1:
                continue
            expected = np.tile(low[m], 2)
            if 3*m+1 >= q:
                assert np.array_equal(expected, high[m+q])
                lifted += 1
            elif 3*m+2 == q:
                assert np.array_equal(expected ^ 1, high[m+q])
                flips += 1
        for m, row in high.items():
            folded = row.copy()
            previous = 0
            for shift, width in steps(2*q, m):
                if not shift:
                    continue
                folded ^= np.roll(folded, previous-shift)
                assert np.array_equal(folded, high[m+shift])
                modulus, depth = short_instance(width)
                if modulus >= 4:
                    _, sample = next(residues(modulus, [depth]))
                    assert np.array_equal(folded, np.tile(sample, 2*q//modulus))
                previous = shift
                groups += 1
    print("Lifted rows, sharp boundary flips, group shifts", lifted, flips, groups)


def is_prime(n):
    return n > 1 and all(n % k for k in range(2, isqrt(n)+1))


def adaptive():
    """One small sweep gives all the reported larger congruence rows."""
    q = 1024
    samples = dict(residues(q, range(341, q)))
    hits = [q-m for m, row in samples.items() if row[0]]
    assert len(hits) == 356
    print("Common positive zero classes", len(hits))
    for size, count, first in ((1 << 28, 42, 677), (1 << 29, 28, 681)):
        prime_degrees = [width for width in hits if is_prime(2*(size-width)+1)]
        assert len(prime_degrees) == count and max(prime_degrees) == first
        m = size-first
        row = samples[q-first]
        assert row[0] == 1
        even_groups = int(row[::2].sum())*(size//q)
        print("Class count, prime degrees, depth, D, E, odd groups with even offset",
              size, count, m, 2*m+1, 2*m+3, even_groups)
    assert (2*m+1, even_groups) == (1_073_740_463, 136_314_880)
    assert form_bound(isqrt((1 << 56)//3)) == 988_204_455 < 2*m+1
    assert m > 4*100_000_000
    return samples


def prize(samples):
    assert SIZE//2 < TARGET < SIZE
    print("Number of shifted classes, prefix length, reduced modulus and depth, known zero-offset bit")
    for shift, width in reversed(list(steps(SIZE, TARGET))):
        amount = 1 << shift.bit_count()
        assert amount == SIZE >> (TARGET+width-1).bit_count()
        modulus, depth = short_instance(width)
        bit = int(samples[1024-width][0]) if width <= 683 else None
        if amount == 64:
            assert shift == 0x6198000 and (modulus, depth) == (8192, 3619)
            saved = Path(__file__).with_name("grid_cube_classes.bits").read_bytes()
            row = np.unpackbits(np.frombuffer(saved, np.uint8), bitorder="little")
            assert len(row) == modulus and int(row.sum()) == 4042
            assert np.array_equal(row[:4096] ^ row[4096:], np.tile(samples[547], 4))
            bit = int(row[0])
        print(amount, width, modulus, depth, bit)
        if amount == 128:
            assert shift == 0x6199000 and bit == 1
        if amount == 4:
            assert (width, modulus, depth) == (1_675_741, 1 << 22, 2_518_563)
    assert (width, modulus, depth) == (102_339_037, SIZE, TARGET)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions")
    ctx.threads = 1
    start = process_time()
    controls()
    prize(adaptive())
    print("CPU seconds", round(process_time()-start, 3))
