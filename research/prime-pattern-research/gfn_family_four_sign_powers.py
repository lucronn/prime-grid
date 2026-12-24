"""Count odd powers and two square classes in the signed quadratic grid."""

from math import gcd, isqrt

from flint import fmpz

from gfn_family_four_sign_recount import HEIGHT, M, RADIUS, direct_norm, primitive_root8
from gfn_family_four_sign_units import fits


UPPER = 992_960**2


def in_box(x, y):
    return (0 < x < RADIUS and x % 2 == 0 and y > 0
            and (RADIUS-x)**2 > 2*y*y and HEIGHT <= abs(x*x-2*y*y) < UPPER)


def hasse(x, y):
    s = gcd(x, y)
    delta = 2 if (x//s) % 2 == 0 else 1
    return abs(x*x-2*y*y) < delta**2*s**4


def odd_powers():
    assert 15**5*RADIUS < HEIGHT and RADIUS < 17**5
    assert 103**3 > RADIUS and 2*73**2 > 103**2
    candidates = []
    for u in range(2, 103, 2):
        for v in range(1, 73):
            x, y = u*(u*u+6*v*v), v*(3*u*u+2*v*v)
            if in_box(x, y):
                assert abs(x*x-2*y*y) == abs(u*u-2*v*v)**3
                candidates.append((x, y))
    largest = max(gcd(x, y) for x, y in candidates)
    feasible = sum(hasse(x, y) for x, y in candidates)
    print("Cubes in box, largest gcd, Hasse passes", len(candidates), largest, feasible)
    assert (len(candidates), largest, feasible) == (6, 8, 0)


def square_rows(multiplier_norm):
    """Root u+v sqrt(2) up to sign. The multiplier is 1 or 2+sqrt(2)."""
    low = isqrt((HEIGHT-1)//multiplier_norm)+1
    high = isqrt((UPPER-1)//multiplier_norm)
    cap = isqrt(RADIUS-1)
    for v in range(-cap, cap+1):
        for left, right in ((low, high), (-high, -low)):
            start = max(0, 2*v*v+left)
            end = 2*v*v+right
            if end < start:
                continue
            first = isqrt(start-1)+1 if start else 0
            for u in range(first, isqrt(end)+1):
                if not u and v < 0:
                    continue
                a, b = u*u+2*v*v, 2*u*v
                x, y = (a, b) if multiplier_norm == 1 else (2*a+2*b, a+2*b)
                assert x*x-2*y*y == multiplier_norm*(u*u-2*v*v)**2
                if in_box(x, y) and hasse(x, y) and any(fits(x, y, k) for k in range(3)):
                    yield x, y


def projected(x, y, q, rho):
    """Evaluate the two defining quadratics separately at both embeddings."""
    alive = [True, True]
    for r in (rho, -rho):
        t = pow(x+r*y, M, q)
        for index, sign in enumerate((-1, 1)):
            if (t*t+sign*r*t+1) % q == 0:
                alive[index] = False
    return tuple(alive)


def main():
    odd_powers()
    rows = [list(square_rows(c)) for c in (1, 2)]
    assert tuple(map(len, rows)) == (22, 38)
    assert len(set(rows[0]+rows[1])) == 60
    assert (929424, 92480) in rows[0] and (929824, 76048) in rows[1]
    print("Geometries by class", *map(len, rows))
    live = [{row: (True, True) for row in group} for group in rows]
    skipped_later = 0
    primes_later = 0
    for lower, upper in ((25, 36), (36, 37), (37, 38)):
        primes = [q for q in range(2**lower+1, 2**upper, 8*M) if fmpz(q).is_prime()]
        skipped = 0
        for q in primes:
            z = primitive_root8(q)
            rho = (z+pow(z, -1, q)) % q
            assert rho*rho % q == 2
            skip = (q-1) % (16*M) != 0
            skipped += skip
            for group in live:
                for (x, y), previous in group.items():
                    result = direct_norm(x, y, q)
                    assert result == projected(x, y, q, rho)
                    if skip:
                        assert all(result)
                    group[x, y] = tuple(a and b for a, b in zip(previous, result, strict=True))
        counts = [sum(sum(signs) for signs in group.values()) for group in live]
        print("Depth, primes, skippable primes, signed survivors", upper, len(primes), skipped, *counts)
        assert all(live[0][929424, 92480]) and all(live[1][929824, 76048])
        if upper == 36:
            rows36 = sum(any(signs) for group in live for signs in group.values())
        else:
            skipped_later += skipped
            primes_later += len(primes)
    # A fixed list of distinct rows entering at 36, with both signs sharing each lookup.
    saved = rows36*skipped_later
    baseline = (5_026_918-1_775_663)*primes_later
    print("Live rows at 36, skippable lookups, full lookups, %", rows36, saved, baseline,
          f"{100*saved/baseline:.9f}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Checks must be enabled")
    main()
