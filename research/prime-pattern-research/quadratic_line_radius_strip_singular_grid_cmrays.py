"""Rationally indexed binary sections of the true normalized slope cuts."""

from collections import Counter
from functools import cache

from quadratic_line_radius_strip_singular_grid_cmartin import slope_traces, split
from quadratic_line_radius_strip_singular_grid_cmcubic import ALT, order
from quadratic_line_radius_strip_singular_grid_cmcycle import closed_walks, determinant, graph
from quadratic_line_radius_strip_singular_grid_cmcutpair import times_q, times_y
from quadratic_line_radius_strip_singular_grid_cmslope import eigenpair, power, scaled_table, translate


def cut_index(x, n, size):
    t = -x*pow(size, -1, n) % n
    a = (t*size+n-1)//n
    assert n*a-t*size == x and 0 <= a <= size
    return a, t


def controls(roots, lengths, walks, cones):
    stats = Counter()
    witness = None
    for n in lengths:
        traces = [power(g, n, 64)[1] for g in roots]
        values = [times_y(trace << n, -i*n, 64) for i, trace in enumerate(traces)]

        @cache
        def block(t, size):
            result = 0
            for i in range((t*size+n-1)//n, ((t+1)*size+n-1)//n):
                result ^= times_q(values[i], n*i-t*size, 2*size)
            return result

        def tail(a, bits):
            result = 0
            for j in range((bits+n-1)//(2*n)):
                if (2*j+1)*n < bits:
                    result ^= traces[a+j] << ((2*j+1)*n)
            return result & ((1 << bits)-1)

        for x in range(n):
            sequence = {}
            for size in (2, 4, 8, 16, 32):
                _, t = cut_index(x, n, size)
                series = block(t, size)
                sequence[size] = series.bit_count() % 2
                prior = size >> order(n)
                if prior in sequence:
                    assert cut_index(x, n, prior)[1] == t
                    stats["digit returns"] += 1
                    if sequence[prior] != sequence[size]:
                        stats["output changes"] += 1
                        if x and witness is None:
                            witness = (n, x, prior, size, sequence[prior], sequence[size])

            for size in (4, 8, 16):
                a, t = cut_index(x, n, size)
                prev_a, prev_t = cut_index(x, n, size//2)
                next_a, next_t = cut_index(x, n, 2*size)
                assert next_a == a+(t % 2)*size
                assert prev_t == 2*t % n and a == prev_a+(prev_t % 2)*(size//2)
                width = 4*size
                local = tail(a, width)
                if size == 4:
                    actual = sum((n in row) << k for k, row in enumerate(cones[a]))
                    assert local & ((1 << len(cones[a]))-1) == actual
                    assert len(cones[a])+2*x >= width
                    stats["determinant"] += 1
                base = times_y(local << (2*x), -t*size, width)
                lifted = base ^ ((base << (3*size)) if t % 2 else 0)
                high = block(next_t, 2*size)
                low = block(t, size)
                earlier = block(prev_t, size//2)
                assert lifted & ((1 << width)-1) == high
                assert high & ((1 << (2*size))-1) == low
                assert low & ((1 << size)-1) == earlier
                stats["blocks"] += 1
                stats["empty"] += a == ((t+1)*size+n-1)//n
                stats["index step"] += t % 2
                p, q = split(low, size)
                first = p & 1
                for j in range(1, size.bit_length()-1):
                    first ^= q >> ((1 << j)-1) & 1
                second = q >> (size-1)
                for r in range(width):
                    expected = times_y(high, -1-r, width)
                    shifted = times_y(base, -1-r, width)
                    preceding = expected >> (size-1) & 1
                    current = expected >> (2*size-1) & 1
                    following = expected >> (width-1)
                    assert preceding == times_y(earlier, -1-r, size) >> (size-1)
                    assert current == times_y(low, -1-r, 2*size) >> (2*size-1)
                    assert following == (shifted >> (width-1)) ^ ((t % 2)*preceding)
                    stats["addresses"] += 1
                    stats["ones"] += following
                    stats["no correction"] += (t % 2)*preceding
                    stats["wrong parity"] += ((t ^ x) % 2)*preceding
                    if r % (2*size) == size:
                        assert (preceding, current) == (first, second)
                        stats["basis pairs"] += 1
                    if x == 0:
                        assert following == (walks[width][n] >> r) & 1
                        stats["walks"] += 1
    print(lengths, dict(stats), "input-cycle counterexample", witness)
    return stats


if __name__ == "__main__":
    table = scaled_table(127, 64)
    roots = [eigenpair(i, 64, table) for i in range(32)]
    walks = {2 << h: closed_walks(graph(h), 13) for h in (3, 4, 5)}
    coefficients = list(map(translate, determinant(graph(5))))
    cones = [slope_traces(coefficients, a, 16 if a < 4 else 8) for a in range(5)]
    stats = controls(roots, (3, 5, 7), walks, cones)
    stats.update(controls(roots, (9, 11, 13), walks, cones))
    assert stats["no correction"] and stats["wrong parity"] and stats["output changes"]
    k = 165309972
    initial = pow(2, k, ALT)
    print("k mod 84, M mod n, t for x=1, x for t=1",
          k % 84, initial, -pow(initial, -1, ALT) % ALT, ALT-initial)
