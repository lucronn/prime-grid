"""Certify the short-relation exclusions and the list-size consequence."""
from time import process_time

import numpy as np
from flint import arb, ctx

from grid_aurif_lcm import T_LOW, survivor_counts
from grid_aurif_tower import M, WIDTH, first_columns


def layers():
    # Signed pair sums at the lowest b. Opposite pairs give the only ties.
    modulus = 5**25
    positive = [pow(2, M*i, modulus) for i in range(WIDTH)]
    values = np.array(positive + [modulus-y for y in positive], dtype=np.int64)
    i, j = np.triu_indices(len(values))
    sums = (values[i] + values[j]) % modulus
    assert np.count_nonzero(sums == 0) == WIDTH
    nonzero = sums[sums != 0]
    assert len(np.unique(nonzero)) == len(nonzero) == 524_288
    assert {pow(x, 2, 3125) for x in positive} == {1, 3124}
    assert pow(2, 4*M, 3125) == 1 and pow(5, 4*M, 16) == 1
    print("Distinct nonzero signed pair sums", len(nonzero))


def separation():
    # Exact range checks on the full grid, before any candidate eliminations.
    minimum_a = min(first_columns())
    t_high = 83_368_225
    assert 2*M*minimum_a > t_high + 12
    assert 3*M*minimum_a > 2*t_high + 12
    assert M*513 > t_high-T_LOW + 6
    assert 4*(T_LOW - M*19*512) > 3*t_high+12
    assert 5**221 > 2**512 and 5**442 > 2**1024

    # Only the neighboring integers on each side of d log_2 5 are relevant.
    log2 = arb(2).log()
    log5 = arb(5).log()
    near = []
    for d in range(1, 442):
        floor = (5**d).bit_length()-1
        for v in (floor, floor+1):
            logratio = M*abs(d*log5 - v*log2)
            assert logratio > (arb(19)/10).log()
            if d <= 220 and not logratio > log5:
                assert logratio < log5
                near.append((d, v))
    assert near == [(146, 339)]
    print("Only close displacement up to span 220", near)


def moore_bound(edges, radius):
    # Bipartite Moore bound for girth >= 2*radius+2 at average degree 2m/n.
    def feasible(n):
        rhs = sum((2*edges-n)**i*n**(radius-i) for i in range(radius+1))
        return n**(radius+1) >= 2*rhs

    lo, hi = 0, edges
    while hi-lo > 1:
        mid = (hi+lo)//2
        if feasible(mid):
            hi = mid
        else:
            lo = mid
    assert feasible(hi) and not feasible(hi-1)
    return hi


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    layers()
    separation()
    edges = int(survivor_counts().sum())
    vertices = moore_bound(edges, 10)
    assert vertices == 2_763_600
    print("Girth, minimum entries, ratio", 22, vertices, edges/vertices)
    # Mixed per-edge signs can be handled by duplicating the smaller side.
    mixed = (2*vertices+2)//3
    assert mixed == 1_842_400
    print("Mixed-sign minimum entries, ratio", mixed, edges/mixed)
    print("CPU seconds", process_time()-start)
