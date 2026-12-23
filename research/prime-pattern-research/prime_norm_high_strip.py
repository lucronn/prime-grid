"""Integer strips around lifted smooth features, using exact scaled arithmetic."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import lcm

from prime_cube_compact import LOG_LO


def smooth(length, slope, offset, error, sign, stats):
    scale = lcm(slope.denominator, offset.denominator, error.denominator*(length-1)**2)
    a, b, radius = (int(z*scale) for z in (slope, offset, error))
    assert 0 < 2*radius < scale
    indices = range(length)
    center = [a*x+b for x in indices]
    truth = [v + sign*radius*(2*x-length+1)**2//(length-1)**2 for x, v in enumerate(center)]
    lower = [(v-radius)//scale for v in center]
    upper = [(v+radius)//scale for v in center]
    exact = [z//scale for z in truth]
    points = [(x, upper[x]) for x in indices if scale*upper[x] >= center[x]-radius]
    assert all(abs(z-v) <= radius for z, v in zip(truth, center))
    stats["wrong lower"] += sum(i != j for i, j in zip(lower, exact))
    stats["wrong upper"] += sum(i != j for i, j in zip(upper, exact))
    if not points:
        assert lower == upper == exact
        stats["empty"] += 1
        return set(), set()

    x0, y0 = points[0]
    x1, y1 = points[-1]
    run = max(1, x1-x0)
    rise = y1-y0

    def line(x):
        return run*y0 + rise*(x-x0)

    if any(run*y != line(x) for x, y in points):
        assert (len(points)-2)*scale <= 4*radius*(length-1)
        stats["rank two"] += 1
        removed = {x for x, _ in points}
        for x in indices:
            if x not in removed:
                assert lower[x] == upper[x] == exact[x]
        return set(), removed

    stats["singleton" if len(points) == 1 else "rank one"] += 1
    above = [run*truth[x] >= scale*line(x) for x in indices]
    cuts = {x for x in range(1, length) if above[x] != above[x-1]}
    stats["two cuts"] += len(cuts) == 2
    assert len(cuts) <= 2
    for x in indices:
        assert (upper[x] if above[x] else lower[x]) == exact[x]
        stats["exact tie"] += run*truth[x] == scale*line(x)
    return cuts, set()


def controls():
    stats = Counter()
    for length, a, d, offset, error in product(
            (8, 17, 32, 63), range(-5, 6), (1, 5, 11, 31),
            (Fraction(0), Fraction(1, 19), Fraction(-1, 7)), (Fraction(1, 64), Fraction(1, 4))):
        starts, missing = {0}, set()
        for sign in (-1, 0, 1):
            cuts, removed = smooth(length, Fraction(a, d), offset, error, sign, stats)
            missing.update(removed)
            starts.update(cuts)
        assert len(starts) <= 7 and len(missing) <= 3*(4*error*(length-1)+2)
        stats["joint blocks"] += 1
        stats["joint pieces"] += len(starts)
        stats["retained"] += length-len(missing)
    assert all(stats[k] for k in ("empty", "rank one", "singleton", "rank two",
                                  "wrong upper", "wrong lower", "two cuts", "exact tie"))
    print("integer strips", dict(stats))


def physical():
    for block_bits, rank in ((48000000, 45000), (52500000, 50000)):
        eta_bits = 8094290
        assert 0 < eta_bits < block_bits
        # At most 2*n/length blocks and 2*rank+1 pieces within each block.
        overhead = 800+4+12+4*rank.bit_length()
        lattice_slack = block_bits-1-(2*rank+1).bit_length()-8000000-overhead*rank
        # 2*(4 eta + 2/length) < 16 eta per feature, with losses weighted at the cap.
        hole_slack = eta_bits-4-rank.bit_length()-8000000
        assert min(lattice_slack, hole_slack) >= 24
        cap = 69/(800*LOG_LO)+Fraction(1, 2**12)+Fraction(2, 2**24)
        assert cap < Fraction(1, 8)
        print("block bits, rank, lattice slack, hole slack, upper",
              block_bits, rank, lattice_slack, hole_slack, float(cap))


if __name__ == "__main__":
    controls()
    physical()
