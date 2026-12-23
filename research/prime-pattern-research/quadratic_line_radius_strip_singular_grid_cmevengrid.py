"""Distance between two normalized tails after the even group section."""

from collections import Counter
from itertools import combinations

from quadratic_line_radius_strip_singular_grid_cmcubic import ALT, START
from quadratic_line_radius_strip_singular_grid_cmdyadic import even, multiply
from quadratic_line_radius_strip_singular_grid_cmnextdigits import roots_through
from quadratic_line_radius_strip_singular_grid_cmslope import power, translate


def order(poly, precision):
    return (poly & -poly).bit_length()-1 if poly else precision


def compare(roots, width, n):
    stats = Counter()
    mask = (1 << width)-1
    raw_mask = (1 << (2*width))-1
    period = 1 << (2*width-1).bit_length()
    traces = [power(g, n % (3*period), 2*width)[1] for g in roots]
    for parity in (0, 1):
        original = []
        normalized = []
        for j in range(8):
            i = 2*j+parity
            tail = 0
            for k in range(1+(2*width-4)//(2*n)):
                tail ^= traces[i+k] << (3+2*n*k)
            tail &= raw_mask
            component = translate(even(translate(tail)))
            assert component == even(tail ^ (tail >> 1))
            stats["projection"] += 1
            assert order(component, width) == 1
            original.append(component)
            tilt = power((11, 0), (-n*j) % period, width)[0]
            normalized.append(multiply(component, tilt, mask))
        for a, b in combinations(range(8), 2):
            gap = b-a
            step = gap & -gap
            if step == 1:
                continue
            expected = 4*step
            actual = order(normalized[a] ^ normalized[b], width)
            assert actual >= expected+parity
            if parity == 0:
                assert actual == expected
            stats["odd start" if parity else "unit slope"] += 1
            stats["gap six"] += gap == 6
            wrong = order(original[a] ^ original[b], width)
            assert wrong == step+1
            stats["missing tilt"] += wrong < expected
    print("Length and counts", n, dict(stats))
    return stats


if __name__ == "__main__":
    width = 18
    roots = roots_through(18, 2*width)
    totals = Counter()
    for length in (7, 13, 19, START, ALT):
        totals.update(compare(roots, width, length))
    print("Total", dict(totals))
