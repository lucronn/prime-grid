"""Recompute projected character changes after summing every field orbit."""

from collections import Counter

from quadratic_line_radius_strip_singular_grid_blocktheta import POLYNOMIALS
from quadratic_line_radius_strip_singular_grid_tracelift import coefficients, index, lift_field
from quadratic_line_radius_strip_singular_grid_tracemode import moments, order


WIDTH = 256
MONOMIAL = [moments(i, WIDTH) for i in range(WIDTH)]


def odd_orbits(n, series, maximum):
    modulus, lifts, traces = lift_field(n)
    unseen = set(lifts)
    while unseen:
        start = min(unseen)
        power = lifts[start]
        length = 0
        while index(power) in unseen:
            unseen.remove(index(power))
            length += 1
            power = power**2 % modulus
        assert index(power) == start and n % length == 0
        # All exponents and traces are constant across this orbit.
        if length % 2 == 0:
            continue
        square = power**2 % modulus
        terms = {}
        for i in range(1, max(maximum, max(series))+1, 2):
            terms[i] = traces[index(power)]
            power = power*square % modulus
        exponent = sum(coeff*terms[i] for i, coeff in series.items()) % WIDTH
        yield exponent, terms


def difference(rows, i, change):
    changed = 0
    for exponent, terms in rows:
        other = (exponent+change*terms[i]) % WIDTH
        changed ^= (1 << exponent) ^ (1 << other)
    expanded = 0
    for j in range(WIDTH):
        if changed >> j & 1:
            expanded ^= MONOMIAL[j]
    return changed, order(expanded)


def check(n, series):
    last = min((1 << n)-2, 127)
    rows = list(odd_orbits(n, series, last))
    stats = Counter()
    for i in range(3, last+1, 2):
        deltas = {16}
        if i in series:
            low = series[i] & -series[i]
            deltas.update(1 << v for v in range(low.bit_length()-1, 8))
            deltas.add(-series[i])
        for change in sorted(deltas):
            price = change & -change
            expected = price+n-i.bit_count()
            changed, first = difference(rows, i, change)
            assert price > i.bit_count()
            if n % 2:
                assert first == expected
            else:
                assert first > expected
            stats["tests"] += 1
            stats["wrong before sum"] += first != price
            stats["true deletions"] += change < 0
            if price == WIDTH//2:
                half = changed >> (WIDTH//2)
                assert changed == half | (half << (WIDTH//2))
                stats["top-bit changes"] += 1
                stats["individual flips"] += changed.bit_count()
                stats["zero-address flips"] += changed & 1
    print(n, len(rows), dict(stats))
    return stats


if __name__ == "__main__":
    series, _ = coefficients(8)
    total = sum((check(n, series) for n in (3, 5, 7, 9, 11)), Counter())
    print("Odd totals", dict(total))
    assert total["tests"] == total["wrong before sum"]
    POLYNOMIALS[4] = 0b10011
    POLYNOMIALS[6] = 0b1000011
    check(4, series)
    check(6, series)
