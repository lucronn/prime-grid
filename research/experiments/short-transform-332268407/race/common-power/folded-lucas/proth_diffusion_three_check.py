"""Multiplicity three via two elementary symmetric variables and binary carries."""

from functools import cache
from itertools import combinations, product
from time import process_time


LABELS = (5, 21, 29)
ALL = 7

# Exponents of t, W=x+y, V=xy and z in the two-carry denominator.
DENOMINATOR = (
    (0, 0, 0, 0), (1, 1, 0, 0), (1, 0, 1, 0), (1, 0, 0, 1),
    (1, 1, 0, 1), (2, 1, 1, 0), (2, 2, 0, 1), (2, 1, 0, 2),
)


def merge(table, key, value):
    combined = table.get(key, 0) ^ value
    if combined:
        table[key] = combined
    else:
        table.pop(key, None)


@cache
def high_weights(carry):
    """High bits of three independent indices, for three ordered weights."""
    rows = {}
    for index, u in enumerate(LABELS):
        total = u-carry
        for v in range(total+1):
            for w in range(total-v+1):
                key = v.bit_count(), w.bit_count(), (total-v-w).bit_count()
                merge(rows, key, 1 << index)
    return rows


def distinct(m):
    """Weights a<b<c. Solve two equalities, two inequalities, and a mod-8 test."""
    steps = {}
    for t, w, v, z in DENOMINATOR:
        for left, right in ((0, 0), (1, 0), (0, 1)):
            da = t+3*z
            db = w+3*z-3*v-left-4*right
            delta = da, db, right-left, z-right-v, left+3*right+4*v
            steps.setdefault((da % 2, db % 2), []).append(delta)

    states = {}
    # Numerator row [1+t z W, V(1+t W)] after the compulsory z.
    for carry, terms in ((1, ((0, 0, 0, 0), (1, 1, 0, 1))),
                         (2, ((0, 0, 1, 0), (1, 1, 1, 0)))):
        for (x, y, z), mask in high_weights(carry).items():
            for dt, dw, dv, dz in terms:
                first = 4+dt+3*(z+dz)-m
                second = dw-1-3*dv+3*(z+dz-y)
                gap1, gap2 = y-x, z+dz-y-dv-1
                residue = (4*dv+3+3*y+x) % 8
                merge(states, (first, second, gap1, gap2, residue), mask)

    for i in range(m.bit_length()):
        updated = {}
        for (a, b, c, d, r), mask in states.items():
            for da, db, dc, dd, dr in steps[a % 2, b % 2]:
                if i < 3 and (r+dr) % 2:
                    continue
                residue = ((r+dr)//2) % (4 >> i) if i < 2 else 0
                key = (a+da)//2, (b+db)//2, (c+dc)//2, (d+dd)//2, residue
                merge(updated, key, mask)
        states = updated
    answer = 0
    for (a, b, c, d, _), mask in states.items():
        if a == b == 0 and min(c, d) >= 0:
            answer ^= mask
    return answer


def mon(t=0, w=0, v=0, z=0):
    return {(t, w, v, z): ALL}


def add(*polys):
    result = {}
    for poly in polys:
        for key, mask in poly.items():
            merge(result, key, mask)
    return result


def mul(*polys):
    result = mon()
    for poly in polys:
        updated = {}
        for (a, b, c, d), left in result.items():
            for (i, j, k, l), right in poly.items():
                if left & right:
                    merge(updated, (a+i, b+j, c+k, d+l), left & right)
        result = updated
    return result


def row_times(row, matrix):
    return [add(*(mul(x, y) for x, y in zip(row, column))) for column in zip(*matrix)]


@cache
def high_bits(carry, shift):
    """High five bits, preserving W for a single selected position of the equal pair."""
    result = {}
    for index, u in enumerate(LABELS):
        for extra in ((2, 8) if shift else (0,)):
            total = u-carry-extra
            if total < 0:
                continue
            # Iterate possible high pieces of the two labels, keeping equal-pair
            # orientations inside W. The disjoint patterns are the OR and AND.
            for occupied in range(total+1):
                both = occupied
                while True:
                    third = total-occupied-both
                    if third >= 0:
                        key = (0, (occupied-both).bit_count(), both.bit_count(),
                               third.bit_count())
                        merge(result, key, 1 << index)
                    if not both:
                        break
                    both = (both-1) & occupied
    return result


def finish(row, shift=False):
    return add(*(mul(poly, high_bits(carry, shift)) for carry, poly in enumerate(row, 1)))


@cache
def fractions():
    """Numerators and denominators after the common weight begins."""
    t, w, v, z = mon(t=1), mon(w=1), mon(v=1), mon(z=1)
    one = mon()
    a = add(w, z)
    b = mul(v, z)
    c = add(v, mul(z, w))
    denom = {entry: ALL for entry in DENOMINATOR}
    q = add(one, mul(t, b))

    # First two rows of the carry resolvent after multiplication by [1,V] or [0,1].
    left = [add(one, mul(t, z, w)), mul(v, add(one, mul(t, w))), {}]
    right = [t, add(one, mul(t, a)), {}]
    ordinary = mul(b, finish(left))
    second = mul(b, finish(right))

    # N/(D q) is the three-carry resolvent. A low S leaves an even number of bits.
    numerator = [[mul(q, add(one, mul(t, c))), mul(q, t, b), {}],
                 [mul(q, t), mul(q, add(one, mul(t, a))), {}],
                 [mul(t, t, a), mul(t, a, add(one, mul(t, a))), denom]]
    shifted = [[one, c, {}], [{}, a, b], [{}, one, c]]
    row = row_times(left, shifted)
    row = row_times(row_times(row, numerator), numerator)
    squared = mul(denom, denom, q, q)
    later = mul(b, add(mul(t, finish(row)), mul(squared, finish(left, True))))
    return (ordinary, denom), (second, denom), (later, mul(denom, squared))


def larger_or_equal(m):
    """The equal pair has greater or equal weight. Exactly one bit of h is set."""
    steps = {}
    for t, w, v, z in DENOMINATOR:
        for h in (0, 1):
            da, db = t+3*v+3*h, w-2*h
            delta = da, db, v+h-z, z+3*v+3*h, h
            steps.setdefault((da % 2, db % 2), []).append(delta)
    states = {}
    for (t, w, v, z), mask in fractions()[1][0].items():
        merge(states, (t+3*v+1-m, w, v-z, (z+3*v) % 8, False), mask)
    for i in range(m.bit_length()):
        updated = {}
        for (a, b, gap, r, used), mask in states.items():
            for da, db, dg, dr, h in steps[a % 2, b % 2]:
                if used and h:
                    continue
                if i < 3 and (r+dr) % 2:
                    continue
                residue = ((r+dr)//2) % (4 >> i) if i < 2 else 0
                key = (a+da)//2, (b+db)//2, (gap+dg)//2, residue, used or h
                merge(updated, key, mask)
        states = updated
    answer = 0
    for (a, b, gap, _, used), mask in states.items():
        if a == b == 0 and gap >= 0 and used:
            answer ^= mask
    return answer


def smaller(m, case):
    """The equal pair starts first. Case 0 or 1 places S up to the third start."""
    numerator, denominator = fractions()[case]
    early = case < 2
    offset = (-2, 0, -1)[case]
    states = {}
    for (t, w, v, z), mask in numerator.items():
        first = t+3*z+1-m
        second = w+3*(z-v)+offset
        bound = 3*(z-v)-(2 if case == 0 else 1) if early else z-v-1
        key = first, second, bound, v % 2 if early else 0, False
        merge(states, key, mask)

    transitions = {}
    for t, w, v, z in denominator:
        for h, extra in product((0, 1), (0, 1) if early else (0,)):
            da = t+3*z
            db = w+3*(z-v)-5*h-4*extra
            dc = 3*(z-v-h)-4*extra if early else z-v-h
            dp = (v+extra+h) % 2 if early else 0
            key = da % 2, db % 2
            transitions.setdefault(key, set()).symmetric_difference_update([(da, db, dc, dp, h)])

    for i in range(m.bit_length()):
        updated = {}
        for (a, b, bound, parity, used), mask in states.items():
            for da, db, dc, dp, h in transitions.get((a % 2, b % 2), ()):
                if used and h:
                    continue
                value = bound+dc
                required = 0
                if i == 0 and case == 0:
                    # Parity of floor((value+1+weight_parity)/2).
                    required = 0 if value % 2 else 1-(parity ^ dp)
                if i == 1 and case == 0 and value % 2 != parity:
                    continue
                if i == 0 and case == 1 and (value+parity+dp) % 2 != 1:
                    continue
                key = (a+da)//2, (b+db)//2, value//2, required, used or h
                merge(updated, key, mask)
        states = updated
    answer = 0
    for (a, b, bound, _, used), mask in states.items():
        if a == b == 0 and bound >= 0 and used:
            answer ^= mask
    return answer


@cache
def lucas(left, right, maximum, parity):
    """XOR disjoint left-4a and right+16a subject to 5a <= maximum."""
    states = {(left-4*parity, right+16*parity, maximum-5*parity)}
    for _ in range(maximum.bit_length()+1):
        updated = set()
        for k, q, bound in states:
            if k & q & 1:
                continue
            even = k//2, q//2, bound//2
            odd = k//2-4, q//2+16, bound//2-5
            updated.symmetric_difference_update((even, odd))
        states = updated
    return sum(min(k, q, bound) >= 0 and not k & q for k, q, bound in states) % 2


def adjacent(value):
    return (value & (value >> 1)).bit_count() % 2


def repeats(m, u):
    """Two copies of one factor, with the A_a cubed correction at equal weight."""
    lower = upper = equal = 0
    for v in range(u):
        w = u-1-v
        x, y = v.bit_count(), w.bit_count()
        g = x+y
        left, right, maximum = m+y-2, -3*m-4*g+4+x, m+g-2
        if (g+adjacent(w)) % 2:
            lower ^= lucas(left, right, maximum, 1)
        if w % 2:
            lower ^= lucas(left, right-1, maximum, 1)
        if g % 2 == 0:
            lower ^= lucas(left, right-2, maximum, 1)

        left, right, maximum = m+y-1, -3*m-4*g-1+x, m+g
        for shift, enabled in enumerate((adjacent(v), v % 2, (1+g) % 2)):
            if enabled:
                strict = lucas(left-shift, right, maximum-1, 0)
                upper ^= strict
                equal ^= strict ^ lucas(left-shift, right, maximum, 0)
        equal ^= lucas(left, right, maximum-1, 0) ^ lucas(left, right, maximum, 0)
    return lower, upper, equal


def components(m):
    assert m >= 15 and m % 2
    paired = [repeats(m, u) for u in LABELS]
    last = [sum(bit << i for i, bit in enumerate(row)) for row in zip(*paired)]
    first = smaller(m, 0) ^ smaller(m, 1) ^ smaller(m, 2)
    return distinct(m), larger_or_equal(m), first, *last


def direct(m, u):
    """Enumerate actual factor labels and recover the six components by complements."""
    target = u << (m-3)
    factors = {}
    for a in range(1, m//3+1):
        for positions in combinations(range(1, m+5-3*a), a-1):
            d = 1+sum(1 << i for i in positions)
            degree = d << (3*a-3)
            if degree <= target:
                factors[degree] = a, adjacent(d >> 1)
    degrees = sorted(factors)
    bits = [0]*6
    for s in range(1, target.bit_length(), 2):
        total = target-(1 << s)
        for index, first in enumerate(degrees):
            if first >= total:
                break
            a, coefficient = factors[first]
            single = total-2*first
            if single in factors:
                b = factors[single][0]
                if a == b:
                    bits[5] ^= coefficient ^ 1
                    bits[1] ^= int(first != single)
                else:
                    bits[3 if a < b else 4] ^= coefficient
            for second in degrees[index+1:]:
                third = total-first-second
                if third <= second:
                    break
                if third not in factors:
                    continue
                low, middle, high = sorted((a, factors[second][0], factors[third][0]))
                if middle == high:
                    bits[1] ^= 1
                elif low == middle:
                    bits[2] ^= 1
                else:
                    bits[0] ^= 1
    return bits


def report(m):
    tick = process_time()
    values = components(m)
    result = 0
    for mask in values:
        result ^= mask
    bits = tuple((result >> i) & 1 for i in range(3))
    print("Exponent, components, bits, CPU", m, values, bits, round(process_time()-tick, 4))
    return values


if __name__ == "__main__":
    started = process_time()
    for exponent in (15, 17, 19, 21):
        values = report(exponent)
        for index, label in enumerate(LABELS):
            assert [mask >> index & 1 for mask in values] == direct(exponent, label)
    print("Independent component comparisons", 4*3*6)
    for exponent in (27, 93, 1175, 1191, 332_192_807):
        report(exponent)
    print("CPU seconds", round(process_time()-started, 4))
