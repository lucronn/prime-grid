"""Factor-free binary recurrence check at an actual 100-million-digit input."""

from functools import lru_cache
from math import lcm
from time import process_time

from proth_cm58wrapbatch import FIRST, SIZE, U, interval, periodic_part


@lru_cache(None)
def masks(maximum):
    bits = 1 << maximum.bit_length()
    ones = (1 << bits)-1
    width = 1
    result = []
    while 2*width < bits:
        result.append((width, ones//((1 << (2*width))+1)))
        width *= 2
    return ones//3, result


def alternate(r, s):
    """Keep the unmodified denominator. No cyclotomic polynomials or partial fractions."""
    parts = [*range(2, r+1), r, r+3]
    period = lcm(*parts) << len(parts).bit_length()
    location = ((232-r)*29*s*s*pow(2, 2*U-1, period) +
                (r+1)*57-r*(r+1)//2) % period
    even, compact = masks(2*sum(parts)+1)
    numerator = 1
    while location:
        for j in parts:
            numerator ^= numerator << j
        numerator >>= location & 1
        numerator &= even
        for step, mask in compact:
            numerator = (numerator | (numerator >> step)) & mask
        location >>= 1
    return numerator & 1


def block_mask(tables):
    """XOR all labels simultaneously using repeated binary words."""
    result = [0]*8
    length = SIZE//8
    part = (1 << length)-1
    for d, row in tables.items():
        word = sum(value << i for i, value in enumerate(row))
        width = d
        while width < length+d:
            word |= word << width
            width *= 2
        for i in range(8):
            result[i] ^= (word >> ((i*length) % d)) & part
    return [word.bit_count() % 2 for word in result]


if __name__ == "__main__":
    start = process_time()
    probe = []
    tables, _ = periodic_part(58, U, probe=probe)
    print("Build CPU", process_time()-start, flush=True)
    blocks = block_mask(tables)
    assert blocks == [interval(tables, i*SIZE//8, (i+1)*SIZE//8) for i in range(8)]
    print("Eighths", blocks, "CPU", process_time()-start, flush=True)
    value = 0
    for r, expected in enumerate(probe, 1):
        bit = alternate(r, FIRST+12)
        assert bit == expected, (r, bit, expected)
        value ^= bit
    assert value == interval(tables, 2, 3) == 1
    print("Label 2 by the full denominator recurrence", value, "CPU", process_time()-start)
