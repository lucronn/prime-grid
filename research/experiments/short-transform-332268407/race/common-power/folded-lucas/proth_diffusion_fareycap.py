"""Sum a whole four-height subtree using its shortest pair sum and integer intervals."""

from functools import cache
from math import isqrt
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_bridge import L
from proth_diffusion_fareyfold import threshold
from proth_diffusion_fareywall import level_nodes, literal, residues, rows, strict_counts
from proth_diffusion_squarerange import HEIGHTS, prime_table, roots


def at_infinity(total, y, k):
    """Z tends to infinity at fixed residues. Apply k-3 folds to y/total."""
    position = y*pow(2, k-3, 2*total) % (2*total)
    distance = min(position, 2*total-position)
    return int(total % 32 in (9, 13, 21)) ^ int(16*distance > total*threshold(total))


def allowed(axis, p, level, k, scale, n, y, total, table):
    """Lift roots for the other coefficient, keeping one period of the signed variable."""
    j = scale.bit_length()-1
    power = pow(2, k-j, n)
    rad = p*pow(4, k-j, 32*n)
    if axis == "z":
        x = total-y
        z = -x*y*pow(total, -1, 32) % 32
    else:
        # The division is exact before taking x modulo 32.
        x = (pow(4, level, 32*total)-y*(total-y))//total % 32
        z = total-y
    for r in roots(p, n, table):
        for u in range(r*power % n, 16*n, n):
            other = ((u*u-rad)//n) % 32
            a, c = n*scale*scale, other
            if axis == "z":
                a, c = c, a
            b = a+c+2*u*scale
            if (a*x+b*y+c*z) % 32 in (1, 31):
                yield u


def bound(p, total, level, k):
    """Strict upper bound on the positive coefficient, rounded down."""
    if level >= k:
        return isqrt(p*total*total-1) >> (level-k)
    return isqrt((p*total*total << (2*(k-level)))-1)


@cache
def radius_residue(rad, shift, period):
    """The largest integer strictly below 2^shift sqrt(rad), modulo period."""
    if shift < 256:
        return isqrt((rad << (2*shift))-1) % period
    upper = fmpz(rad) << (2*shift)
    limit = (upper-1).isqrt()
    assert limit*limit < upper <= (limit+1)**2
    return int(limit % period)


def evaluate(axis, total, y, level, k, trace=None):
    """Use axis x with total E=y+z or axis z with total D=x+y."""
    assert k >= 3 and level >= 3 and axis in ("x", "z")
    maximum = bound(7, total, level, k)
    assert maximum.bit_length() <= 2*k
    table = prime_table(maximum)
    parity = at_infinity(total, y, k) if axis == "z" else 0
    shift = min(k, level)
    for p in HEIGHTS:
        for index in range(1, bound(p, total, level, k)+1):
            valuation = (index & -index).bit_length()-1
            if valuation % 2 or (axis == "x" and valuation):
                continue
            n = index >> valuation
            scale = 1 << (valuation//2)
            lifts = tuple(allowed(axis, p, level, k, scale, n, y, total, table))
            if not lifts:
                continue
            rad = (p*total*total << (2*(k-shift))) - (index*index << (2*(level-shift)))
            step = scale*total
            period = 16*n*step
            limit = radius_residue(rad, shift, period)
            offsets = [(index*y+u*step) % period for u in lifts]
            count = sum((limit-a)//period-(-limit-1-a)//period for a in offsets)
            parity ^= count % 2
            if trace is not None:
                trace.append((p, index, rad, shift, period, limit, sorted(offsets), count))
    return parity


def shortest(node, level, k):
    x, y, z = node
    if x <= z:
        return evaluate("z", x+y, y, level, k)
    return evaluate("x", y+z, y, level, k)


def check_tables():
    checked = 0
    for k in (3, 4, 5):
        negative = [(a, b, c) for a, b, c in rows(k) if c < 0]
        for x, y, z in residues():
            total = sum((a*x+b*y+c*z) % 32 in (1, 31) for a, b, c in negative)
            assert total % 2 == ((x+y) % 32 in (9, 13, 21))
            checked += 1
    print("Negative C table checks", checked)


def check_trees():
    comparisons = cross = 0
    for level in range(3, 10):
        for node in level_nodes(level)[1:]:
            x, y, z = node
            for k in range(3, 7):
                expected = literal(node, k)
                assert shortest(node, level, k) == expected
                comparisons += 1
                if bound(7, max(x+y, y+z), level, k) < min(1 << (2*k), 65):
                    other = evaluate("x", y+z, y, level, k) if x <= z else evaluate("z", x+y, y, level, k)
                    assert other == expected
                    cross += 1
    print("Complete trees and second-axis checks", comparisons, cross)


def check_cuts():
    """The whole coordinate at several cuts, against the original strict inequalities."""
    comparisons = 0
    for h in (11, 12, 13, 14, 15, 16):
        counts = strict_counts(h)
        # H at each first child counts the solutions of one valuation exactly.
        first = sum(evaluate("x", 16, 4, r+1, h-r) for r in range(2, h//2+3))
        assert first % 2 == sum(counts) % 2
        for level in range(h//2+3, h-1):
            k = h+1-level
            total = sum(shortest(t, level, k) for t in level_nodes(level)[1:])
            assert total % 2 == first % 2
            comparisons += 1
    print("Complete level cuts against direct counts", comparisons)


def check_switch(n):
    # D=5, x=3, y=2. The next choice either keeps D or gives E'=20.
    level = n+2
    assert n >= 4 and n % 4 == 0 and pow(4, level, 5) == 1
    assert at_infinity(5, 2, n) == 0
    parent_rows = []
    switched_rows = []
    parent = evaluate("z", 5, 2, level, n, parent_rows)
    small = evaluate("z", 5, 4, level+1, n-1)
    switched = evaluate("x", 20, 6, level+1, n-1, switched_rows)
    assert parent == (small ^ switched) and small == 0
    if n <= 16:
        node = 3, 2, ((1 << (2*level))-6)//5
        assert parent == literal(node, n)
    else:
        print("Target level, depth, subtree, smaller, switched", level, n-3, parent, small, switched)
        print("Parent intervals", parent_rows)
        print("Switched intervals", switched_rows)
        assert parent == 1
        assert parent_rows == [(7, 3, 31, n, 240, 169, [41, 71, 121, 151], 7)]
        assert switched_rows == [(7, 3, 496, n-1, 960, 818, [178, 238, 338, 398, 658, 718, 818, 878], 15)]


def check_thresholds(last=11):
    """Count all distinct nodes with min(D,E) <= B directly and via roots of -1."""
    limit = 1 << last
    counts = [0]*(limit+1)
    for n in range(1, limit+1, 2):
        counts[n] = sum((u*u+1) % n == 0 for u in range(n))
    for n in range(1, limit+1):
        counts[n] += counts[n-1]

    comparisons = 0
    for level in range(3, last+1):
        size = 1 << level
        grouped = [0]*(size+1)
        for x, y, z in level_nodes(level)[1:]:
            width = min(x+y, y+z)
            assert 3*width*width <= 4*size*size
            if width <= size:
                grouped[width] += 1
        for b in range(1, size+1):
            grouped[b] += grouped[b-1]
            twice = counts[b]-1-int(b >= 4)
            twice += sum((1 << (j-1))*counts[b >> (2*j)] for j in range(1, level+1))
            assert twice == 2*grouped[b] and 8*twice <= 27*b
            comparisons += 1
    print("Threshold counts checked", comparisons)


def check_cap_sizes():
    check_thresholds()
    for level in (10, 13, 16):
        nodes = level_nodes(level)
        x_short = z_short = 0
        for x, y, z in nodes:
            x_short += 7*(8*(y+z))**2 <= 4**level
            z_short += 7*(8*(x+y))**2 <= 4**level
        print("Level, population, E cap including tie, D cap", level, len(nodes), x_short, z_short)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    check_tables()
    check_trees()
    check_cap_sizes()
    check_cuts()
    for small_n in (4, 8, 12, 16):
        check_switch(small_n)
    target = ((L+1)//2-1)//2
    assert target == 41_524_100
    check_switch(target)
    print("CPU seconds", round(process_time()-start, 4))
