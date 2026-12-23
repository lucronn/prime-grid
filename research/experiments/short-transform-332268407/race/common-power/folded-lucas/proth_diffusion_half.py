"""Traverse one half of each reflected continued-fraction period for d=58."""

from math import gcd, isqrt
from time import process_time

from flint import ctx

from proth_diffusion_cycles import calculate, cycle_starts, direct, orbit, pell, reduced_states


def endpoints(root, h):
    return (h, root-root % h), (4*h, root-(root-2*h) % (4*h))


def half_periods(scale):
    assert scale >= 8 and scale & (scale-1) == 0
    target = 58*scale*scale
    root = isqrt(target)
    points = []
    lengths = []
    for h in (1, 29):
        (a, b), stop = endpoints(root, h)
        c = (target-b*b)//a
        length = 0
        while (a, b) != stop:
            digit = (root+b)//a
            next_b = digit*a-b
            next_a = c+digit*(b-next_b)
            if abs(next_a-a) == 1 and gcd(next_a+a, next_b) == 1:
                points.append((next_a+a, 2*next_b))
            a, b, c = next_a, next_b, a
            length += 1
        lengths.append(length)
    return points, lengths


def check_endpoints():
    assert pell(58) == (19_603, 2_574)
    assert [(s, len(list(orbit(58, s)))) for s in cycle_starts(58)] == [
        ((6, 2), 7), ((3, 5), 5)]
    for power in range(3, 7):
        target = 58 << (2*power)
        root = isqrt(target)
        expected = {point for h in (1, 29) for point in endpoints(root, h)}
        observed = {(a, b) for a, b in reduced_states(target) if (2*b) % a == 0}
        assert observed == expected


def main():
    ctx.threads = 1
    check_endpoints()
    scales = [1 << power for power in range(3, 16)]
    start = process_time()
    results = [half_periods(scale) for scale in scales]
    half_time = process_time()-start
    start = process_time()
    full = [calculate(58, scale) for scale in scales]
    full_time = process_time()-start
    start = process_time()
    reference = [direct(1+232*scale**2) for scale in scales]
    direct_time = process_time()-start
    total = 0
    for scale, (points, lengths), (whole, kept, visits), circle in zip(
            scales, results, full, reference):
        assert len(points) == len(set(points))
        assert set(points) == whole == circle
        assert kept == 2 and visits == sum(lengths)
        total += sum(lengths)
        if scale in (8, 16, 32, 128, 32768):
            root = isqrt(58*scale**2)
            print("Scale", scale, "endpoints", [endpoints(root, h) for h in (1, 29)],
                  "half lengths", lengths, "pairs", points)
    assert total == 291_982
    print("Scales, half steps, full steps", len(scales), total, 2*total)
    print("CPU seconds for half, full viable, circle",
          *(round(t, 6) for t in (half_time, full_time, direct_time)))


if __name__ == "__main__":
    main()
