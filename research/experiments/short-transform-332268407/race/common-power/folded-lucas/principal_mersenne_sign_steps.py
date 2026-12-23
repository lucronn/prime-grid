"""Exact controls for orientation changes in the Mersenne odd-power parity test."""

from fractions import Fraction
from itertools import combinations_with_replacement, permutations, product
from math import gcd


def phase_span(order, frequencies, steps):
    return min(max(min((k*w) % order, (-k*w) % order) for w in steps)
               for k in frequencies)


def denominator(order, span):
    return (order+span-1)//span


def controls():
    p = 7
    prime = (1 << p)-1
    n = (prime-1)//(2*p)
    kernel = {pow(x, 2*p, prime) for x in range(1, prime)}
    generator = next(x for x in kernel if len({pow(x, j, prime) for j in range(n)}) == n)
    group = [pow(generator, j, prime) for j in range(n)]
    assert len(kernel) == n == 9
    signed = [prime-x for x in group]
    assert set(signed) == {pow(x, p, prime) for x in range(1, prime)
                           if pow(x, prime//2, prime) == prime-1}
    tables = []
    for mask in range(1 << n):
        orient = {y: (mask >> j) & 1 for j, y in enumerate(group)}
        orient.update({prime-y: 1-orient[y] for y in group})
        rows = []
        for w in signed:
            changes = {y: orient[y]*(1-orient[w*y % prime]) for y in orient}
            k = sum(changes.values())
            costs = [sum(changes[y] ^ changes[y*u % prime] for y in group)
                     for u in signed]
            assert costs[0] == k
            assert all(x % 2 == 1 for x in costs)
            assert 2*sum(costs) >= n*k
            rows.append(costs)
        tables.append(rows)
    assert [min(rows[r][0] for rows in tables) for r in range(n)] == [
        gcd(r, n) for r in range(n)]
    print("orientations, paired masks, cycle minima",
          len(tables), len(tables)*n*n, [gcd(r, n) for r in range(n)])

    step_tests = 0
    for indices in combinations_with_replacement(range(n), 3):
        powers = [r if r % 2 else r+n for r in indices]
        span = phase_span(2*n, range(1, 2*n, 2), powers)
        bound = denominator(2*n, span)
        for rows in tables:
            weight = sum(rows[r][0] for r in indices)
            assert 2*(bound+1)*weight >= n
            step_tests += 1

    paired_tests = 0
    for a, b in combinations_with_replacement(range(n), 2):
        span = phase_span(n, range(1, n), (a, b))
        if span == 0:
            continue
        bound = denominator(n, span)
        for rows in tables:
            for row in rows:
                for j in range(n):
                    shifts = row[(j+a) % n]+row[(j+b) % n]
                    assert row[0] <= 2*(bound+1)*(shifts+2*row[j])+row[j]
                    paired_tests += 1
    print("simultaneous step checks, paired shift checks", step_tests, paired_tests)


def window_checks():
    # The element -g generates a cycle of nine pairs in the p=7 example.
    n = 9
    for width in range(1, 6):
        count = changed = 0
        for priorities in permutations(range(width+1)):
            left = min(range(width), key=priorities.__getitem__)
            right = min(range(1, width+1), key=priorities.__getitem__)
            for signs in range(1 << (width+1)):
                changed += ((signs >> left) ^ (signs >> right)) & 1
                count += 1
        assert changed*(width+1) == count
        print("window width, exact trials, flip fraction", width, count, Fraction(changed, count))
    for winner in range(n):
        for signs in range(1 << n):
            # The second occurrence of the winning pair has opposite sign.
            choices = []
            for start in range(n+1):
                target = winner if start <= winner else winner+n
                choices.append(((signs >> (target % n)) & 1) ^ (target >= n))
            assert sum(a != b for a, b in zip(choices, choices[1:])) == 1
    print("full-window one-step checks", n*(1 << n))


def simultaneous_windows():
    p = 13
    prime = (1 << p)-1
    n = (prime-1)//(2*p)
    generator = next(pow(x, 2*p, prime) for x in range(2, prime)
                     if all(pow(x, 2*p*(n//q), prime) != 1 for q in (3, 5, 7)))
    assert n == 315 and pow(generator, n, prime) == 1
    for dimension, width in ((2, 4), (3, 2), (3, 3)):
        steps = [-pow(generator, (2*width+1)**i, prime) % prime for i in range(dimension)]
        points = set()
        for indices in product(range(width), repeat=dimension):
            y = 1
            for step, index in zip(steps, indices):
                y = y*pow(step, index, prime) % prime
            points.add(y)
        assert len(points) == width**dimension
        for step in steps:
            shifted = {step*y % prime for y in points}
            union = points | shifted
            assert len({min(y, prime-y) for y in union}) == len(union)
            # Condition on which pair attains minimum priority in the union.
            probability = Fraction(len(points ^ shifted), 2*len(union))
            assert probability == Fraction(1, width+1)
        print("simultaneous dimension, width, points, step fraction",
              dimension, width, len(points), probability)


def limits():
    assert Fraction(2, 1 << 67)+Fraction(43, 40*3**41) < Fraction(1, 1 << 64)

    def log_bound(p, m):
        exponent = (p+67+m-1)//m+2
        assert (exponent-2)*m >= p+67
        return exponent

    for p in (332_192_807, 335_544_235, 500_000_000):
        assert 2*p+1 < 1 << 30
        for m in (2, 3, 129):
            steps = p-32-log_bound(p, m)
            print("p bound, V count, total downward-step exponent", p, m, steps)
        paired = p-40-log_bound(p, 3)-log_bound(p, 42)
        print("p bound, 3 by 43 grid, support exponent", p, paired)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    controls()
    window_checks()
    simultaneous_windows()
    limits()
