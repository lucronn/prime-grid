"""Count simultaneous equal-cube patterns by exact intersections of cones."""

from collections import Counter
from itertools import accumulate, combinations
from math import gcd

from prime_thirteen_queens import FIRST, STEP, RANGE, half_turn, linear, paths, rank

ORTHANT = frozenset(tuple(int(i == j) for j in range(6)) for i in range(6))


def pivots(path):
    """All points of this path around which a wrapped half-turn preserves it."""
    return [(r, j) for r, j in zip(RANGE, path) if all(
        rank(path[rank(2*r - i)+6] + k - 2*j) == 0 for i, k in zip(RANGE, path)
    )]


def equations(path):
    """Return both equations in the six *gaps*, rather than offsets."""
    rows = [(path.index(j)-6, path.index(-j)-6) for j in range(1, 7)]
    for power in (1, 2):
        coeff = [i**power - j**power for i, j in rows]
        yield tuple(sum(coeff[k:]) for k in range(6))


def cut(rays, normal):
    """Intersect a cone in the nonnegative orthant with a plane through zero."""
    zero = set()
    positive = []
    negative = []
    for ray in rays:
        value = sum(x*y for x, y in zip(ray, normal))
        if not value:
            zero.add(ray)
        elif value > 0:
            positive.append((ray, value))
        else:
            negative.append((ray, -value))
    for a, scale_a in positive:
        for b, scale_b in negative:
            intersection = tuple(x*scale_b + y*scale_a for x, y in zip(a, b))
            divisor = gcd(*intersection)
            zero.add(tuple(x//divisor for x in intersection))

    # Here a ray is extreme iff its support is minimal among nonzero vectors.
    # If a coordinate vanishes on the entire intersection, no strict gaps fit.
    if not zero or not all(any(column) for column in zip(*zero)):
        return frozenset()
    supports = {r: {i for i, x in enumerate(r) if x} for r in zero}
    return frozenset(r for r, mask in supports.items()
                     if not any(other < mask for other in supports.values()))


def impose(rays, system):
    for eq in system:
        rays = cut(rays, eq)
        if not rays:
            break
    return rays


def intersections(routes):
    """Merge identical cones. Each state includes all equations it forces."""
    systems = {r: tuple(equations(r)) for r in routes}
    viable = {r: eq for r, eq in systems.items() if impose(ORTHANT, eq)}
    pending = [ORTHANT]
    visited = {ORTHANT}
    while pending:
        rays = pending.pop()
        forced = []
        for path, eq in viable.items():
            smaller = impose(rays, eq)
            if smaller == rays:
                forced.append(path)
            elif smaller and smaller not in visited:
                visited.add(smaller)
                pending.append(smaller)
        yield rays, tuple(forced)


def scale_sieve(widths, path):
    """Find all positive integer scales with both signs prime in all rows.

    Exclude scales where a value falls below two. Sieve the two affine forms
    per row, taking care to preserve a prime when the value equals the divisor.
    """
    from math import isqrt
    from structure import primes_through

    forms = [(FIRST+i*STEP, sign*widths[abs(j)-1]) for i, j in enumerate(path)
             if j for sign in (-1, 1)]
    limit = min((p-2)//h for p, h in forms if h > 0)
    flags = bytearray([1]) * (limit+1)
    flags[0] = 0
    for q in primes_through(isqrt(FIRST+12*STEP+limit*widths[-1])):
        for p, h in forms:
            if h % q == 0:
                assert p % q
                continue
            start = -p*pow(h, -1, q) % q
            count = (limit-start)//q+1
            exact, rem = divmod(q-p, h)
            keep = not rem and 1 <= exact <= limit and flags[exact]
            flags[start::q] = bytes(count)
            if keep:
                flags[exact] = 1
        if not any(flags):
            return limit, q, []
    return limit, None, [i for i, live in enumerate(flags) if live]


def main():
    routes = paths()
    centers = {r: pivots(r) for r in routes}
    counts = Counter((linear(r), half_turn(r), len(c)) for r, c in centers.items())
    print("Linear, centered, number of pivots", counts)
    assert counts == {(True, True, 13): 5, (False, True, 1): 13, (False, False, 1): 156}

    found = list(intersections(routes))
    possible = {p for _, group in found for p in group}
    assert len(possible) == 52 and sum(map(half_turn, possible)) == 12
    print("Feasible, with half-turn", len(possible), sum(map(half_turn, possible)))
    print("Different cones by number of forced matches", sorted(Counter(
        len(group) for _, group in found).items()))
    print("Pairs of compatible paths", len({pair for _, group in found
                                             for pair in combinations(group, 2)}))
    many = [(rays, group) for rays, group in found if len(group) >= 6]
    assert len(many) == 2
    results = {}
    for rays, group in many:
        ray, = rays
        widths = tuple(accumulate(ray))
        divisors = []
        for path in group:
            bound, last, survivors = scale_sieve(widths, path)
            assert bound > 0 and not survivors
            divisors.append(last)
        results[widths] = len(group), sum(map(half_turn, group)), max(divisors)
    print("Widths to matches, centered matches and last divisor on saved line", results)
    assert results == {(1, 2, 3, 4, 5, 6): (10, 4, 157), (14, 15, 16, 30, 31, 58): (6, 2, 37)}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    main()
