"""Exact finite-field check of the two-end character transform with colors."""

from collections import Counter
from itertools import product

from quadratic_line_radius_strip_singular_grid_middle import (
    ROOT, SIGNS, advance, backward, dot, direct,
)

FIELD = 998_244_353


def character(e, power):
    order = 1 << (e-2)
    modulus = 1 << e
    root = pow(3, (FIELD-1)//order*power, FIELD)
    assert pow(root, order//2, FIELD) == FIELD-1
    values = {}
    r = value = 1
    for _ in range(order):
        values[r] = values[-r % modulus] = value
        value = value*root % FIELD
        r = 5*r % modulus
    assert len(values) == 2*order
    return lambda x: values[x % modulus]


def transform(h, middle, char, weights):
    # A key is (fixed last prefix bits, fixed first suffix bits).
    # The remaining early prefix bits are provisionally all positive.
    reference = advance(ROOT, (1,)*h+middle)
    entries = {((), y): value*char(dot(backward(y), reference)) % FIELD
               for y, value in weights.items()}
    count = 0
    for i in range(h):
        new = {}
        for left in product(SIGNS, repeat=i):
            p = (1,)*(h-i-1)
            c0 = advance(ROOT, p+(1,)+left+middle)
            c1 = advance(ROOT, p+(-1,)+left+middle)
            for right in product(SIGNS, repeat=h-i-1):
                a = entries[left, right+(1,)]
                b = entries[left, right+(-1,)]
                row = backward(right+(1,)*(i+1))
                twist = char(dot(row, c1))*pow(char(dot(row, c0)), -1, FIELD) % FIELD
                new[(1,)+left, right] = (a+b) % FIELD
                new[(-1,)+left, right] = twist*(a-b) % FIELD
                count += 1
        entries = new
    assert count == h*(1 << (h-1))
    return {word: value for (word, _), value in entries.items()}


def phase_control(h, middle, power):
    k = 2*h+len(middle)
    target = (-1)**(k+1) % 9
    words = list(product(SIGNS, repeat=h))
    data = {y: (j+1)**2+13 for j, y in enumerate(words)}
    e = h+len(middle)+4
    char = character(e, power)
    columns = {x: advance(ROOT, x+middle) for x in words}
    uncolored = {x: 0 for x in words}
    colored = uncolored.copy()
    wrong = uncolored.copy()
    by_form = {y: tuple(v % 9 for v in backward(y)) for y in words}
    forms = set(by_form.values())
    assert len(forms) <= 36
    # Use the full original recurrence, including the terminal sign.
    for x in words:
        for y in words:
            a, b, _ = advance(ROOT, x+middle+y[:-1])
            w = b+y[-1]*a
            term = char(w)*data[y] % FIELD
            uncolored[x] = (uncolored[x]+term) % FIELD
            if w % 9 == target:
                colored[x] = (colored[x]+term) % FIELD
            if w % 9 == -target % 9:
                wrong[x] = (wrong[x]+term) % FIELD
    assert transform(h, middle, char, data) == uncolored
    actual = {x: 0 for x in words}
    for form in forms:
        values = {y: data[y] if by_form[y] == form else 0 for y in words}
        result = transform(h, middle, char, values)
        for x in words:
            if dot(form, columns[x]) % 9 == target:
                actual[x] = (actual[x]+result[x]) % FIELD
    assert actual == colored
    failures = [sum(wrong[x] != colored[x] for x in words)]
    for shift in (-1, 1):
        other = character(e+shift, power)
        trial = transform(h, middle, other, data)
        failures.append(sum(trial[x] != sum(other(dot(backward(y), columns[x]))*data[y]
                                            for y in words) % FIELD for x in words))
    return len(forms), failures


def odd_bit(word, start):
    return sum(s < 0 for i, s in enumerate(word, start) if i % 2) % 2


def signed_join(k, lag):
    h = k//3
    assert 3*h == k
    w = 1+(9 << (k-lag-5))
    labels, expected, _ = direct(k, lag, w)
    words = list(product(SIGNS, repeat=h))
    first = [(advance(ROOT, x), odd_bit(x, 1)) for x in words]
    last = [(backward(y), odd_bit(y, 2*h+1)) for y in words]
    target = (-1)**(k+1)*w
    need = ((k+1)//2+k+1) % 2
    modulus = 9 << (k-lag-1)
    cut = 16 << h
    left = right = joined = 0
    observed = Counter()
    for bridge in words:
        mid = odd_bit(bridge, h+1)
        anchor = advance(first[0][0], bridge)
        origin = dot(last[0][0], anchor)
        bins = {}
        for vector, j in first:
            v = advance(vector, bridge)
            bins.setdefault((dot(last[0][0], v) % cut, j), []).append(v)
        counts = Counter()
        for row, j in last:
            residue = pow(dot(row, anchor), -1, cut)*origin*target % cut
            key = (residue, need ^ mid ^ j)
            counts[key] += 1
            for v in bins.get(key, ()):
                joined += 1
                value = dot(row, v)
                if (value-target) % modulus == 0:
                    observed[(-1)**(k+1)*value] += 1
        left += sum(len(group)**2 for group in bins.values())
        right += sum(n*n for n in counts.values())
    assert left == right == (1 << (2*h))+(1 << (2*h-3))-(1 << (h-1))
    assert observed == expected and all(x in labels for x in observed)
    print("Signed k, joined, collision sum", k, joined, left)


if __name__ == "__main__":
    failures = [0, 0, 0]
    for h in range(1, 8):
        for bridge in ((), (-1, 1)):
            size, errors = phase_control(h, bridge, 2*h+1)
            failures = [x+y for x, y in zip(failures, errors)]
            print("Width, intervening signs, forms, errors", h, len(bridge), size, errors)
    print("Total failures wrong sign, lower and higher conductor", failures)
    assert min(failures) > 0
    for case in ((12, 3), (15, 4), (18, 5), (21, 6), (24, 6)):
        signed_join(*case)
