"""Transpose the parity functional in the signed-address and cyclic u bases."""

from collections import Counter, defaultdict
from functools import cache
from math import comb, isqrt, log2

from quadratic_line_radius_strip_singular_grid_cmdyadic import (
    certificate, delta, multiply, positions, ratios, square, step,
)
from quadratic_line_radius_strip_singular_grid_cmsection import mark


def change_of_coordinate(q):
    """Map powers of X in the t and v coordinates and tabulate the shift v=1+u."""
    mask = (1 << q)-1
    x_t = delta(q-1)
    x_v = sum(1 << i for i in (1, 2, 5, 6))
    t_powers = [1]
    v_powers = [1]
    shifts = [1]
    for _ in range(1, q):
        t_powers.append(multiply(x_t, t_powers[-1], mask))
        v_powers.append(multiply(x_v, v_powers[-1], mask))
        shifts.append(shifts[-1] ^ (shifts[-1] << 1))
    return t_powers, v_powers, shifts


def cyclic_word(series, coordinates):
    t_powers, v_powers, shifts = coordinates
    series &= (1 << len(shifts))-1
    transformed = 0
    while series:
        index = (series & -series).bit_length()-1
        series ^= t_powers[index]
        transformed ^= v_powers[index]
    word = 0
    for index in positions(transformed):
        word ^= shifts[index]
    return word


def direct_inputs(q):
    """Independently recover u from D=u+u² and expand e_1 through e_(2Q)."""
    mask = (1 << (q+1))-1
    current = delta(q) ^ delta(q, 5)
    u = 1
    power = current
    while power:
        u ^= power
        power = square(power, mask)
    inputs = []
    for _ in range(2*q):
        inputs.append(sum(1 << (q-i) for i in positions(current)))
        current = multiply(u, current, mask)
    return inputs


def recurrence_length(word, q):
    length = 0
    while word:
        word ^= ((word << 1) & ((1 << q)-1)) | (word >> (q-1))
        length += 1
        assert length <= q
    return length


def rank(rows):
    pivots = {}
    for row in rows:
        while row:
            position = row.bit_length()
            if position not in pivots:
                pivots[position] = row
                break
            row ^= pivots[position]
    return len(pivots)


def check_step(coeffs):
    width = len(coeffs)
    tests = 0
    for j in range(1, 10):
        row = step([1 << j]+[0]*(width-1), coeffs, True)
        for g in range(width):
            for w in range(width):
                r = (w-g) % width
                bit = sum(word.bit_count() for b, word in enumerate(row)
                          if b & r == r) & 1
                y = pow(5, r, 4*width)
                expected = (y == 1 and j % 2 == 1) or (y == 4*width-3)
                assert bit == expected
                tests += 1
    print("One-step checks with shifted inputs", tests)


def check(n, stats):
    q = 1 << n
    coordinates = change_of_coordinate(q)
    inputs = direct_inputs(q)
    count = (isqrt(8*q-7)+1)//2
    for h in range(1, 6):
        width = 1 << h
        masks = ratios(h, q)
        marked = Counter()
        if n % 2 == 0:
            for x in range(1, isqrt(8*q)+1, 2):
                label = 8*q-x*x
                signed = x if x % 4 == 1 else -x
                if label % 5 in (2, 3):
                    marked[signed % (4*width)] ^= mark(label)
        rows = {}
        depth = min(h, (n+1)//2)
        for w, series in masks.items():
            cyclic = cyclic_word(series, coordinates)
            rows[w] = cyclic
            y = min(w, 4*width-w)
            shift = (y*y-1)//8
            assert recurrence_length(cyclic, q) == max(0, q-shift)
            stats["recurrences"] += 1
            if shift < q:
                minimum = 1 << shift.bit_count()
                assert cyclic.bit_count() >= minimum
                stats["active rows"] += 1
                stats["above minimum"] += cyclic.bit_count() > minimum
                stats["support"] += cyclic.bit_count()
                stats["minimum"] += minimum
                stats["shorter periods"] += shift >= q//2
            for j, source in enumerate(inputs, 1):
                expected = (source & series).bit_count() & 1
                assert expected == (cyclic >> (-j % q) & 1)
                stats["direct bits"] += 1
                if j <= q:
                    stats["wrong sign"] += expected != (cyclic >> (j % q) & 1)
                    top = coordinates[2][shift] if shift < q else 0
                    stats["monomial errors"] += expected != (top >> (-j % q) & 1)
                    if j == 1 and n % 2 == 0:
                        assert expected == marked[w]
                        stats["integer parents"] += 1
                        stats["odd parents"] += expected
            if shift < q:
                half = (1 << (q//2))-1
                assert (cyclic & half == cyclic >> (q//2)) == (shift >= q//2)
        assert rank(rows.values()) == min(width, count)
        stats["ranks"] += 1
        for prefix in range(depth+1):
            total = sum(word.bit_count() for w, word in rows.items()
                        if (w-1) % (4 << prefix) == 0)
            assert total >= 3**(depth-prefix)
            stats["prefix bounds"] += 1


def square_witness(q, rho):
    y = 1
    modulus = 8
    while modulus < 8*q:
        if (7*y*y+1+8*rho) % (2*modulus):
            y += modulus//2
        modulus *= 2
    if y % 7 == 0:
        y = 4*q-y
    m, remainder = divmod(7*y*y+1+8*rho, 8*q)
    assert 0 < y < 4*q and y % 7 and not remainder and 1 <= m <= 14*q-6
    return m


def norm_bit(index):
    total = 16*index-2
    answers = 0
    for y in range(1, isqrt(total//5)+1, 2):
        rest = total-5*y*y
        answers += isqrt(rest)**2 == rest
    return answers % 2


@cache
def first_hit(q, rho):
    stop = square_witness(q, rho)
    assert norm_bit(q*stop-rho)
    return next(i for i in range(stop) if norm_bit(q*(i+1)-rho))


def restricted(n, stats):
    size = 1 << n
    coordinates = change_of_coordinate(size)
    for h in range(1, 6):
        width = 1 << h
        words = {}
        for w, series in ratios(h, size).items():
            y = min(w, 4*width-w)
            words[(y*y-1)//8] = cyclic_word(series, coordinates)
        odd_mask = sum(1 << i for i in range(1, size, 2))
        active = sum(c < size for c in words)
        assert rank(word & odd_mask for word in words.values()) == active-1
        stats["odd ranks"] += 1
        for s in range(min(n, h)+1):
            q = 1 << s
            length = size//q
            groups = defaultdict(list)
            visible = Counter()
            for c, word in words.items():
                quotient, rho = divmod(c, q)
                sample = sum(((word >> (q*i+q-1)) & 1) << i for i in range(length))
                groups[rho].append(sample)
                order = quotient+first_hit(q, rho)
                visible[rho] += order < length
                assert recurrence_length(sample, length) == max(0, length-order)
                stats["samples"] += 1
                stats["wrong recurrence ignoring b"] += max(0, length-quotient) != max(0, length-order)
                if order < length:
                    assert sample.bit_count() >= 1 << order.bit_count()
                    stats["visible"] += 1
            for rho, rows in groups.items():
                assert rank(rows) == visible[rho]
                stats["ranks"] += 1
                if visible[rho] == len(rows):
                    assert sum(row.bit_count() for row in rows) >= 3**(h-s)
                    stats["full ranks"] += 1


def sparse_starts():
    exponent = 166096422-2112
    first = next(i for i in range(5) if (1+(9+18*i)*pow(2, exponent-1, 5)) % 5 == 0)
    assert first == 1
    bits = 2037
    for maximum in (61, 768, 900):
        exceptional = sum(comb(bits, j) for j in range(maximum+1))
        print("Maximum weight, log2 exceptional fraction", maximum,
              round(log2(exceptional)-bits, 6))


if __name__ == "__main__":
    check_step(certificate())
    for window in (range(1, 7), range(7, 10)):
        stats = Counter()
        for n in window:
            check(n, stats)
        print("Steps", window, dict(stats))
    for s in range(6):
        q = 1 << s
        hits = [first_hit(q, rho) for rho in range(q)]
        print("s, first b, largest b", s, hits[0], max(hits))
    for s in range(6, 65):
        square_witness(1 << s, 0)
        square_witness(1 << s, (1 << s)-1)
    for window in (range(1, 10), range(10, 11)):
        stats = Counter()
        for n in window:
            restricted(n, stats)
        print("Restricted", window, dict(stats))
    sparse_starts()
