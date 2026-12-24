"""Enumerate every color and weight for fixed small abelian error groups."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, lcm


def miss(colors, shifts, size):
    bad = Fraction(1, colors**shifts)
    return bad + (1-bad)/size


def stream(colors, shifts, size, count):
    """Keep the integer weights, including their carries across the bit limit."""
    for tape in product(range(colors), repeat=count+shifts-1):
        rows = Counter()
        for draw in product(range(size), repeat=(colors-1)*shifts):
            values = [0]*count
            for i in range(count):
                for h, color in enumerate(tape[i:i+shifts]):
                    if color:
                        values[i] += draw[h*(colors-1)+color-1]
            rows[tuple(values)] += 1
        yield tape, rows


def high_component(moduli, errors, size):
    """Return a normalized order-p projection of a large cyclic component."""
    for index, modulus in enumerate(moduli):
        # The five test groups use only these prime divisors.
        for p in (2, 3, 5):
            if modulus % p:
                continue
            power = 1
            while modulus % (p*power) == 0:
                power *= p
            column = [error[index] for error in errors]
            divisor = gcd(power, *column)
            if power//divisor >= size:
                return p, tuple((x//divisor) % p for x in column)
    return None


def loses_rank(tape, projection, colors, shifts):
    p, row = projection
    for h in range(shifts):
        buckets = [0]*colors
        for i, x in enumerate(row):
            buckets[tape[i+h]] += x
        if any(x % p for x in buckets[1:]):
            return False
    return True


def weighted_sum(moduli, errors, weights):
    return tuple(sum(w*x for w, x in zip(weights, col)) % q
                 for q, col in zip(moduli, zip(*errors)))


def enumerate_group(moduli, count, colors, shifts, size):
    elements = list(product(*(range(q) for q in moduli)))
    rows = list(stream(colors, shifts, size, count))
    draws = size**((colors-1)*shifts)
    assert all(weights.total() == draws for _, weights in rows)
    # Include both the all-zero convention and alternating color-zero constants.
    offsets = {}
    for tape, _ in rows:
        offsets[tape] = tuple(1+(size-1)*sum(tape[i+h] == 0 for h in range(0, shifts, 2))
                              for i in range(count))
    choices = set().union(*(row.keys() for _, row in rows))
    alternate = {tape: {key: tuple(x+y for x, y in zip(key, offsets[tape])) for key in weights}
                 for tape, weights in rows}
    choices.update(key for row in alternate.values() for key in row.values())
    tested = mixed = bad_total = 0
    worst = worst_alternate = Fraction(0)
    for errors in product(elements, repeat=count):
        projection = high_component(moduli, errors, size)
        if projection is None:
            for error in errors:
                order = lcm(*(q//gcd(q, v) for q, v in zip(moduli, error)))
                if order > size:
                    mixed += 1
                    break
            continue
        tested += 1
        # Independent direct computation of the sum in every cyclic coordinate.
        values = {key: weighted_sum(moduli, errors, key) for key in choices}
        total, other = Counter(), Counter()
        bad = 0
        for tape, weights in rows:
            sums, shifted = Counter(), Counter()
            for key, multiplicity in weights.items():
                sums[values[key]] += multiplicity
                shifted[values[alternate[tape][key]]] += multiplicity
            assert sorted(sums.values()) == sorted(shifted.values())
            other.update(shifted)
            if loses_rank(tape, projection, colors, shifts):
                bad += 1
            else:
                assert max(sums.values())*size <= draws
            total.update(sums)
        assert bad*colors**shifts <= len(rows)
        bad_total += bad
        peak, changed = max(total.values()), max(other.values())
        assert size*max(peak, changed) <= (len(rows)+(size-1)*bad)*draws
        worst = max(worst, Fraction(peak, len(rows)*draws))
        worst_alternate = max(worst_alternate, Fraction(changed, len(rows)*draws))
    assert tested and bad_total and worst <= miss(colors, shifts, size)
    if moduli == (2, 2):
        assert worst == miss(colors, shifts, size)
    print("Group, tested, mixed outside bound, bad tapes, peak, alternating, limit",
          moduli, tested, mixed, bad_total, str(worst), str(worst_alternate),
          str(miss(colors, shifts, size)))
    return tested, mixed


def sliding():
    """Using overlapping digit windows alone permits a telescoping error."""
    for bits in (3, 37):
        size = 1 << bits
        modulus = 2*size
        # Errors (-1,2,-1) with the last weight fixed to one.
        boundary = [size*high-low for low, high in product(range(2), repeat=2)]
        assert sum(x % modulus == 0 for x in boundary) == 1
        if bits == 3:
            values = [-(1+(t % size))+2*(1+(t >> 1))-1 for t in range(modulus)]
            assert Counter(values) == Counter({x: size//2 for x in boundary})
        for block in (1, 11, 131072):
            endpoint = -(pow(2, block, modulus)-1)**2
            assert (endpoint*size) % modulus == size
    print("Sliding digit miss", Fraction(1, 4))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    tests = [
        ((2, 2), 3, 3, 2, 2),
        ((5,), 3, 2, 2, 4),
        ((8,), 3, 2, 2, 4),
        ((9,), 2, 2, 3, 4),
        ((8, 6), 2, 2, 2, 4),
    ]
    counts = [enumerate_group(*args) for args in tests]
    assert counts == [(63, 0), (124, 0), (504, 0), (72, 0), (2160, 108)]
    print("Error vectors tested", sum(n for n, _ in counts))
    sliding()
    for m, k in ((3, 25), (4, 20), (5, 17), (6, 15), (7, 14), (8, 13)):
        rate = miss(m, k, 1 << 37)
        assert rate < Fraction(1, 10**11)
        print("Colors, shifts, upper bound", m, k, float(rate))
