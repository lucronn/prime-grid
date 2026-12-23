"""Global denominator bounds for reciprocal sums on the packed prime grid."""
from fractions import Fraction
from itertools import combinations
from math import prod
from time import process_time

from flint import ctx, fmpq, fmpq_mat, fmpz_mat
from gmpy2 import mpz

from grid_axis_packed import CUTOFF, DEPTH, OFF, choices, multiplier, wheel
from grid_axis_reciprocal import LABEL_LOG_FLOOR, SQUARES, loss
from grid_axis_window import records


def bit_floor(m, low, high, scale, weight_bits):
    """Lower bound on log2 of the denominator, for at least 2m terms."""
    compulsory = 2 * sum((j - 1) * (2*m + 1 - 2*j) for j in range(1, m + 1))
    return (2*m * ((scale * low).bit_length() - 1 - weight_bits)
            - m * low.bit_length() - (2*m*m - m) * high.bit_length()
            + compulsory - 3)


def check_grid(depth, off, radix_bits, power, m, exhaustive):
    """Compare the rational determinant with an independent sum over minors."""
    weights = choices(depth, off, radix_bits)
    x = [int(multiplier(j, off, weights))**2 for j in range(1 << depth)]
    scale = 1 << power
    labels = [1 + scale * v for v in x]
    assert all(2*a < b for a, b in zip(x, x[1:]))
    common = x[0] * x[-1]
    assert all(a*b == common for a, b in zip(x, reversed(x)))
    ncols = 2*m
    basis = [[u**i for i in range(m-1, 0, -1)] + [v**i for i in range(m+1)]
             for u, v in zip(reversed(x), x)]
    if exhaustive:
        selections = (group for size in range(ncols, len(x)+1)
                      for group in combinations(range(len(x)), size))
    elif ncols == 40:
        selections = [tuple(range(20)) + tuple(range(len(x)-20, len(x)))]
    else:
        selections = [tuple(range(len(x)))]
    count = 0
    for subset in selections:
        for w in ([1]*len(x), [2*j+1 for j in range(len(x))]):
            credits = {j: fmpq(w[j], labels[j]) for j in subset}
            if ncols == 40:
                # Square evaluation matrix: avoid intermediate rational growth.
                det = fmpz_mat([basis[j] for j in subset]).det()**2 * prod(credits.values())
            else:
                gram = fmpq_mat([[sum(credits[j]*basis[j][a]*basis[j][b] for j in subset)
                                  for b in range(ncols)] for a in range(ncols)])
                det = gram.det()
            denominator = int(sum(credits.values()).denominator)
            assert det > 0 and (det * denominator).denominator == 1
            if exhaustive or len(subset) == ncols:
                minors = fmpq(0)
                for group in combinations(subset, ncols):
                    delta = prod(x[j]-x[i] for i, j in combinations(group, 2))
                    numerator = common**(m*(m-1)) * delta**2
                    minors += numerator * prod(credits[j]/x[j]**(2*m-2) for j in group)
                assert det == minors
            floor = bit_floor(m, x[0], x[-1], scale, (max(w)-1).bit_length())
            assert floor > 0 and det * (1 << floor) < 1
            assert denominator > (1 << floor)
            count += 1
    print("Depth, dimension, exact Gram checks", depth, ncols, count)


def full_grid():
    choices_on = choices(DEPTH, OFF, 2*DEPTH+2)
    low = mpz(OFF)**(2*DEPTH)
    high = prod(choices_on)**2
    # Verify the endpoint and exponent lengths without forming a full candidate product.
    scale = wheel(CUTOFF)**2 << 114_371_854
    assert (scale*low).bit_length() - 1 == LABEL_LOG_FLOOR
    assert (low.bit_length(), high.bit_length()) == (8_050, 8_396_658)
    assert (scale*low*high//2).bit_length() - 1 == SQUARES
    holes = set(records()[:, 1].tolist())
    assert (1 << DEPTH) - len(holes) == 8_388_094
    floor = bit_floor(20, low, high, scale, 0)
    assert floor == 6_738_163_097
    print("Global log2 denominator floor and minimum bytes", floor, (floor+8)//8)
    year_bytes = 320_000_000_000 * 365 * 86_400
    # Three full convolutions, four external array transfers apiece.
    traffic = 3 * 4 * Fraction(199, 100) * 2 * floor / 8
    print("Minimum bytes per square and T4-years at 320 GB/s",
          int(traffic), float(traffic*SQUARES/year_bytes))
    assert traffic*SQUARES > year_bytes
    # A single fixed 18-bit block suffices to bound the complete LCM.
    members = (1 << 18) - sum(j >> 18 == 7 for j in holes)
    assert members == 262_138
    lcm_floor = members * LABEL_LOG_FLOOR - loss(18)
    failure = Fraction(DEPTH*100, CUTOFF)
    print("LCM floor, 99 percent of floor in TB, write years, exceptional fraction at most",
          lcm_floor, .99*lcm_floor/8e12, .99*lcm_floor*SQUARES/(8*year_bytes), float(failure))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions for this replay")
    ctx.threads = 1
    start = process_time()
    check_grid(3, 1, 0, 128, 2, True)
    check_grid(3, 1, 0, 256, 3, True)
    check_grid(4, 5, 10, 2048, 6, False)
    check_grid(6, 1, 0, 4096, 20, False)
    full_grid()
    print("CPU seconds after imports", process_time()-start)
