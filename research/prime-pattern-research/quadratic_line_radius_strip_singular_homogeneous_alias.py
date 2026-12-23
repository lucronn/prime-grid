"""Full-input rescalings on independent starts with one common stride."""

from collections import Counter
from math import ceil, gcd, log, pi, sin

A = 117_510_945
U = 332_192_831
J_BITS = 166_098_000
LEVELS = (A-3)//2+1


def production():
    s_lower = 332_192_808-(A+48_574_161+2)
    s_upper = 332_192_809-(A+48_284_613+1)
    assert s_lower == 166_107_700 and s_upper == 166_397_250
    assert 2+A < 2**28
    # log2 of the bounds. No production-scale integer is constructed.
    tau_bits = 3*255+ceil(s_upper/8)
    log_bits = 28
    mean_gcd_bits = 48_574_161+2+27
    grid = 2+2*log_bits+max(s_upper-2*J_BITS, mean_gcd_bits+tau_bits-J_BITS)+1
    rounding = 140+27-s_lower
    assert grid < -96_000_000 and rounding < -96_000_000
    assert 2*LEVELS*1025 < 2**27*1024
    # 2^(0.47*U) bounds the number of strings of weight <= U/10.
    assert 10**100 < 2**47*9**90
    sparse = ceil(47*U/100)+27+70+1+max(-J_BITS, rounding)
    assert sparse < -9_900_000
    print("Stride bits, grid, rounding and sparse exponents", s_lower, s_upper, grid, rounding, sparse)


def grid_checks():
    grids = 0
    largest = 0.0
    for size in range(2, 65):
        for n in (1, size//2, size, size+1, 2*size+3):
            for shift in range(8):
                total = 0.0
                for j in range(size):
                    x = (8*j+shift)/(8*size)
                    total += abs(sin(pi*n*x)/sin(pi*x)) if x else n
                limit = n+2*size*(1+log(size))
                assert total < limit
                largest = max(largest, total/limit)
                grids += 1
    for a in range(1, 12):
        base = 2**a
        assert 2*sum(gcd(base, b) for b in range(base)) == base*(2+a)
    print("Shifted grids, largest ratio", grids, largest)


def check_endpoint(a, first, other, step, n, m, delta, stats):
    D = 2**a
    s = step//m
    diff = (other-first)//m
    reduced = s//gcd(s, delta)
    parent = first+(8-n)*step
    target = other+(n-1)*step
    for scale in (1, 25, 49):
        common = gcd(s, delta*scale)
        w = s//common
        witnesses = [h for h in range(s) if ((delta*scale+m*h)*parent-delta*scale*target) % step == 0]
        if gcd(first, step) == 1 or scale == 1:
            compact = [common*z for z in range(w)
                       if (z*first-delta*scale//common*diff) % w == 0]
            assert witnesses == compact
            stats["congruences"] += 1
        if scale != 1:
            continue
        if gcd(first, step) != 1:
            stats["missing"] += not witnesses
            stats["multiple"] += len(witnesses) > 1
            continue
        z = delta//common*diff*pow(first, -1, reduced) % reduced
        assert witnesses == [common*z]
        g = delta+m*common*z
        assert g < step and g % delta == 0
        k = g//delta
        lam = (g-delta)//D
        offset = (g-1-lam)//3
        assert g-delta+D*(3*offset+1-g) == 0
        t = (target-k*parent)//(step//delta)
        v = (parent+1-D)//(3*D)
        index = g*v+offset+t*(step//(3*D))
        period = delta*(step//(3*D))
        labels = [D//delta*(3*(index-r*period)+1)-1 for r in range(index//period+1)]
        assert labels == [other+i*step for i in reversed(range(n))]
        stats["aliases"] += 1
        stats["labels"] += n


def controls(heights):
    stats = Counter()
    for a in heights:
        D = 2**a
        m = 15*D
        C = 8*m+D*(2*pow(D, -1, 15) % 15)-1
        for s in (17, 18, 20, 21, 25, 32, 35, 36):
            step = m*s
            for source, dest, n in ((0, 4, 6), (4, 0, 3)):
                for j in range((a-3)//2+1):
                    delta = D//(8*4**j)
                    w = s//gcd(s, delta)
                    for u in range(source, source+4):
                        first = C+m*u
                        for v in range(dest, dest+4):
                            check_endpoint(a, first, C+m*v, step, n, m, delta, stats)
                        if gcd(first, step) == 1 and w > 4:
                            # At most four inverse images are possible at this fixed start.
                            stats["nonuniform"] += 1
        shared = C+m*((-C*pow(m, -1, 7)) % 7)
        assert shared % 7 == 0 and shared+7*m < 35*m
        overlaps = Counter()
        check_endpoint(a, shared, shared+7*m, 35*m, 6, m, 1, overlaps)
        assert overlaps["multiple"] == 1
        stats["extra shared-prime controls"] += 1
    assert all(stats[key] for key in ("nonuniform", "missing", "aliases"))
    print("Heights", heights, dict(stats))


if __name__ == "__main__":
    production()
    grid_checks()
    controls((7, 9))
    controls((11, 13))
