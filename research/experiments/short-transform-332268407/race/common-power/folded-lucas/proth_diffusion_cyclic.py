"""Cyclic fold of the binary pair product and a squarefree Cartier transfer."""

from functools import cache
from math import comb
from time import process_time


def cyclic_fold(m):
    """Return the folded coefficients as bits indexed by 0,...,2^m-2."""
    period = (1 << m) - 1
    depth = (m & -m).bit_length() - 1
    result = 1
    if depth % 2 == 0:
        result ^= (1 << period) - 1
    for a in range(1, depth + 1):
        divisor = (1 << (m >> a)) + 1
        result ^= sum(1 << k for k in range(0, period, divisor))
    return result


def toggle(states, key):
    if key in states:
        states.remove(key)
    else:
        states.add(key)


@cache
def reduce_power(n):
    """Write f_i^n as an XOR of f_i^keep (x^2 f_{i-1}^2)^push."""
    if n <= 1:
        return ((n, 0),)
    terms = set(reduce_power(n - 1))
    for keep, push in reduce_power(n - 2):
        toggle(terms, (keep, push + 1))
    return tuple(terms)


def section(states, target):
    """Eliminate the bottom vertex and read the low bit of target."""
    width = target.bit_length()
    work = set()
    for shift, edges, mask in states:
        minimum = shift + mask - mask.bit_count()
        for degree in range(width):
            initial = minimum + degree + 2 * ((1 << degree) - 1)
            if initial > target:
                break
            toggle(work, (shift + degree, edges + degree, mask, degree, 0))

    # Each position of mask changes from input e_i to output f_i in place.
    for i in range(width, 0, -1):
        updated = set()
        for shift, edges, mask, degree, pending in work:
            occupied = (mask >> i) & 1
            cleared = mask ^ (occupied << i)
            extra = int(degree == i)
            remaining = degree if degree < i else 0
            for drop in range(occupied + 1):
                multiplicity = pending + extra + occupied - drop
                for keep, push in reduce_power(multiplicity):
                    lower = drop + 2 * push
                    new_mask = cleared | (keep << i)
                    toggle(updated, (shift + lower, edges, new_mask, remaining, lower))
        work = updated

    result = set()
    for shift, edges, mask, _, _ in work:
        if shift % 2 != target % 2:
            continue
        # f_0 = 1. The remaining product of e_i starts at mask - popcount(mask).
        if (shift >> 1) + mask - mask.bit_count() <= target >> 1:
            toggle(result, (shift >> 1, edges, mask))
    return result


def edge_counts(target):
    """Return the edge counts having odd multiplicity at one unrestricted target."""
    states = {(0, 0, 0)}
    while target and states:
        states = section(states, target)
        target >>= 1
    return {edges for shift, edges, mask in states if shift == 0 and mask == 0}


def shifted(target):
    """Coefficient of P(x^2,x), the product over odd three-bit indices."""
    count = 0
    for r in range(target % 2, min(target, comb(target.bit_length(), 2)) + 1, 2):
        count ^= int(r in edge_counts((target - r) // 2))
    return count


def direct(m):
    """Literal edge products with and without an edge-count variable."""
    rows = [1]
    plain = 1
    odd = 1
    for j in range(1, m):
        for i in range(j):
            power = (1 << i) + (1 << j)
            rows.append(0)
            for r in range(len(rows) - 1, 0, -1):
                rows[r] ^= rows[r - 1] << power
            plain ^= plain << power
            odd ^= odd << (2 * power + 1)
    return rows, plain, odd


def check():
    folded_checks = comparisons = errors = tagged = odd_cases = odd_ones = 0
    example = None
    for m in range(2, 13):
        period = (1 << m) - 1
        rows, plain, odd = direct(m)
        mask = (1 << period) - 1
        tail = plain
        observed = 0
        while tail:
            observed ^= tail & mask
            tail >>= period
        assert observed == cyclic_fold(m)
        folded_checks += period
        if m >= 5:
            for n in range(period - 31, period + 1):
                errors += ((plain >> n) ^ (observed >> (n % period))) & 1
                comparisons += 1
        if m == 9:
            example = (plain >> period) & 1, observed & 1
            assert example == (1, 0)

        # P(x,1) times the row of edges beginning at vertex zero is one.
        reciprocal = plain
        for j in range(1, m):
            reciprocal ^= reciprocal << (1 + (1 << j))
        assert reciprocal & ((1 << (period + 2)) - 1) == 1

        if m > 9:
            continue
        for offset in (0, 1, 2, 3, 5, 8, 13, 21, 29):
            n = (1 << m) - offset
            if n < 0:
                continue
            expected = {r for r, row in enumerate(rows) if (row >> n) & 1}
            assert edge_counts(n) == expected
            tagged += 1
        if m <= 7:
            for n in (period, period - 1, period - 2):
                value = shifted(n)
                assert value == (odd >> n) & 1
                odd_cases += 1
                odd_ones += value
    print("Folded coefficients, isolated comparisons, disagreements",
          folded_checks, comparisons, errors)
    print("Degree 511, isolated and folded", example)
    print("Edge-count polynomials, shifted bits, shifted ones",
          tagged, odd_cases, odd_ones)


if __name__ == "__main__":
    start = process_time()
    check()
    print("CPU seconds", round(process_time() - start, 4))
