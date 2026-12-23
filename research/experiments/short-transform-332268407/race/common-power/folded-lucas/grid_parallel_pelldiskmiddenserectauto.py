"""An automatic norm-form proof and finite checks of the conductor bound."""

from math import gcd, isqrt

from flint import fmpz, fmpz_poly


def small_certificate():
    x = fmpz_poly([0, 1])
    cyclo = x**8 - x**4 + 1
    cubic = (x - 1) ** 3 + 2
    n = int(cyclo.resultant(cubic))

    # Eliminate the quadratic term without assuming the modulus is prime.
    quadratic = cyclo % cubic
    lead = int(quadratic[2])
    remainder = lead * cubic - x * quadratic
    linear = lead * remainder - int(remainder[2]) * quadratic
    assert linear.degree() == 1 and gcd(int(linear[1]), n) == 1
    root = -int(linear[0]) * pow(int(linear[1]), -1, n) % n
    assert gcd(n, 6) == 1 and cyclo(root) % n == cubic(root) % n == 0
    minimum = 1 + 3 * 12**2
    assert 1 < n < minimum**2
    print("Resultant, simultaneous root, divisor minimum", n, root, minimum)
    assert fmpz(n).is_prime() and n == 97**2 + 432 * 10**2


def split_primes(limit):
    represented = {
        x * x + 432 * y * y
        for y in range(1, isqrt(limit // 432) + 1)
        for x in range(1, isqrt(limit - 432 * y * y) + 1)
    }
    tested = passed = 0
    for q in range(25, limit + 1, 24):
        if fmpz(q).is_prime():
            tested += 1
            cube = pow(2, (q - 1) // 3, q) == 1
            assert cube == (q in represented)
            passed += cube
    print("Primes congruent to one mod 24, represented", tested, passed)


def projective_units(f):
    """Quotient units u + v sqrt(-3) by multiplication by scalar units."""
    scalars = [s for s in range(1, f) if gcd(s, f) == 1]
    reps, index = [], {}
    for u in range(f):
        for v in range(f):
            if (u, v) in index or gcd(u * u + 3 * v * v, f) > 1:
                continue
            for s in scalars:
                index[u * s % f, v * s % f] = len(reps)
            reps.append((u, v))
    assert len(reps) == f and len(index) == f * len(scalars)

    def multiply(i, j):
        a, b = reps[i]
        c, d = reps[j]
        return index[(a * c - 3 * b * d) % f, (a * d + b * c) % f]

    return reps, index[1, 0], multiply


def multiplier_costs(f, reps):
    cutoff = 1
    while (cutoff + 1) ** 3 < 3 * f * f:
        cutoff += 1
    costs = {}
    for x in range(-isqrt(cutoff), isqrt(cutoff) + 1):
        for y in range(isqrt(cutoff // 3) + 1):
            c = x * x + 3 * y * y
            if 1 <= c <= cutoff:
                for i, (u, v) in enumerate(reps):
                    if (x * v + y * u) % f == 0:
                        costs[i] = min(c, costs.get(i, c))
    return costs


def subgroups(f):
    reps, identity, multiply = projective_units(f)
    costs = multiplier_costs(f, reps)
    cycles = set()
    for i in costs:
        powers = {identity}
        element = i
        while element != identity and element in costs:
            powers.add(element)
            element = multiply(element, i)
        if element == identity:
            cycles.add(frozenset(powers))
    pending = [frozenset({identity})]
    seen = set(pending)
    while pending:
        group = pending.pop()
        cost = max(costs[h] for h in group)
        assert len(group) ** 2 <= 36 * cost
        if cost == 1:
            assert len(group) == 1
        for cycle in cycles:
            if not cycle <= group:
                extension = frozenset(multiply(i, j) for i in group for j in cycle)
                if extension not in seen and all(h in costs for h in extension):
                    seen.add(extension)
                    pending.append(extension)
    return len(seen), max(map(len, seen))


def check_conductors():
    conductors = sorted(
        2**a * 3**b for a in range(8) for b in range(5) if 2 <= 2**a * 3**b <= 216
    )
    results = [subgroups(f) for f in conductors]
    print(
        "Conductors, subgroups, largest",
        len(results),
        sum(n for n, _ in results),
        max(s for _, s in results),
    )
    assert 27 * (2**29) ** 2 < 2**63
    assert 28 * 110000 == 3080000
    assert 27 * (2**1539997) ** 2 < 2**3080000
    assert 4 * 83069377 == 332277508


if __name__ == "__main__":
    small_certificate()
    split_primes(200_000)
    check_conductors()
