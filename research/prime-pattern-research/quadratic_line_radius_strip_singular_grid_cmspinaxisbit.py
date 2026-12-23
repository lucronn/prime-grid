"""Exact one-prime word parity at arbitrary heights and small signed log depths."""

from collections import Counter
from itertools import product
from math import gcd

import numpy as np

from quadratic_line_radius_strip_singular_grid_cmfivebranch import START, step
from quadratic_line_radius_strip_singular_grid_cmspinjoin import spin
from quadratic_line_radius_strip_singular_grid_cmspinpanels import log_table

HEIGHT = 166490646
POLYS = {
    7: 0xA0,
    17: 0x4E6628,
    23: 0x1FD2C54240,
    31: 0x14B70CE5F40000,
    41: 0x11A175CB12FED65D479E9DE2164,
}


def shell(p):
    # Canonical coordinates on the quotient by simultaneous negation.
    def reduce(point):
        first = next(x for x in point if x % p)
        inv = pow(first, -1, p)
        return tuple(x*inv % p for x in point)

    points = [reduce(START)]
    index = {points[0]: 0}
    images = [[], []]
    for point in points:
        for bit, sign in enumerate((1, -1)):
            child = reduce(step(point, sign))
            if child not in index:
                index[child] = len(points)
                points.append(child)
            images[bit].append(index[child])
    size = len(points)
    split = pow(-10, (p-1)//2, p) == 1
    assert size == p*(p+(1 if split else -1))//2
    axis = index[0, 0, 1]
    bad = [i for i, (u, v, _) in enumerate(points) if (12*u*u-8*u*v+3*v*v) % p == 0]
    assert len(bad) == (2*p-1 if split else 1)
    assert images[0][axis] == images[1][axis]
    assert all(sorted(image) == list(range(size)) for image in images)
    return images, axis, bad


def image_rows(images):
    return [(1 << i) ^ (1 << j) for i, j in zip(*images)]


def apply(rows, active):
    value = 0
    while active:
        bit = active & -active
        value ^= rows[bit.bit_length()-1]
        active ^= bit
    return value


def recurrence(rows, start):
    # First dependence among the exact Krylov vectors over F_2.
    powers = []
    pivots = {}
    current = start
    for i in range(len(rows)+1):
        reduced = current
        coeff = 1 << i
        while reduced:
            high = reduced.bit_length()-1
            if high not in pivots:
                pivots[high] = reduced, coeff
                break
            pivot, recording = pivots[high]
            reduced ^= pivot
            coeff ^= recording
        if not reduced:
            return powers, coeff
        powers.append(current)
        current = apply(rows, current)
    raise AssertionError("Missing dependence")


def power(n, modulus):
    # T^n in the binary polynomial quotient, using squaring and a single shift.
    value = 1
    for digit in bin(n)[2:]:
        square = 0
        while value:
            bit = value & -value
            square |= 1 << (2*(bit.bit_length()-1))
            value ^= bit
        value = square << int(digit)
        while value.bit_length() >= modulus.bit_length():
            value ^= modulus << (value.bit_length()-modulus.bit_length())
    return value


def verify_full(images, polynomial):
    size = len(images[0])
    identity = [1 << i for i in range(size)]
    rows = identity
    for digit in bin(polynomial)[3:]:
        rows = [rows[i] ^ rows[j] for i, j in zip(*images)]
        if digit == "1":
            rows = [row ^ unit for row, unit in zip(rows, identity)]
    assert not any(rows)


def ordinary(p, data):
    images, axis, bad = data
    rows = image_rows(images)
    verify_full(images, POLYS[p])
    powers, seed_poly = recurrence(rows, 1)
    assert apply(powers, seed_poly ^ (1 << len(powers))) == apply(rows, powers[-1])
    at_height = apply(powers, power(HEIGHT, seed_poly))
    axis_bit = (at_height >> axis) & 1
    trial_bit = sum((at_height >> i) & 1 for i in bad) % 2
    print("Prime, dimension, seed polynomial, height axis/trial", p, len(rows),
          hex(seed_poly), axis_bit, trial_bit)
    if p == 7:
        inverse = [list(np.argsort(image).tolist()) for image in images]
        back = image_rows(inverse)
        assert seed_poly == 0x28
        assert recurrence(back, 1 << axis)[1] == 0x50
        assert recurrence(back, sum(1 << i for i in bad))[1] == 0x50
        assert recurrence(rows, 1 << axis)[1] == 2
        for k in range(8):
            state = apply(powers, power(k, seed_poly))
            assert (state >> axis) & 1 == int(k >= 3 and k % 2 == 1)
            assert sum((state >> i) & 1 for i in bad) % 2 == int(k < 3 or k % 2 == 0)
    return axis_bit, trial_bit


def direct():
    truth = Counter()
    joint = Counter()
    for length in range(2, 13):
        for signs in product((1, -1), repeat=length):
            folded = (-signs[0],)+signs[1:-1]+(-signs[-1],)
            a, z, b = spin(folded, False)
            n = (8 << (2*length))-z*z
            assert n == 2*a*a+5*b*b
            y = log_table(6)[z % 256]
            for p in POLYS:
                if gcd(a, b) % p == 0:
                    truth[p, length, "axis"] ^= 1 << y
                if n % p == 0:
                    truth[p, length, "trial"] ^= 1 << y
            joint[length] ^= int(n % (7*17) == 0)
    return truth, joint


def fold(poly, q):
    result = 0
    while poly:
        result ^= poly & ((1 << q)-1)
        poly >>= q
    return result


def run_bits(bits):
    node = START
    for bit in bits:
        node = step(node, 1-2*bit)
    return node[2]


def seven_derivative(data):
    images, axis, bad = data
    rows = image_rows(images)
    plus = [1 << i for i in images[0]]
    trial = sum(1 << i for i in bad)

    def project(x):
        for _ in range(6):
            x = apply(rows, x)
        return x

    def derivative(x):
        first = apply(plus, apply(rows, x))
        second = apply(rows, apply(plus, x))
        return project(first ^ second)

    basis = {}
    for i in range(len(rows)):
        x = project(1 << i)
        assert project(x) == x
        while x and x.bit_length() in basis:
            x ^= basis[x.bit_length()]
        if x:
            basis[x.bit_length()] = x
    for seed in (1, rows[0]):
        start = project(seed)
        first = derivative(start)
        second = derivative(first)
        assert derivative(second) == first
        for v in (first, second):
            assert (v >> axis) & 1 and (v & trial).bit_count() % 2 == 1
        print("Stable rank, seed, first, second", len(basis), hex(start), hex(first), hex(second))


def check_cycles(outputs, start, q, stats):
    assert len(outputs) == start+2*q
    for x in range(start, len(outputs)):
        for y in range(start, len(outputs)):
            if x == y:
                continue
            diff = abs(x-y)
            order = (diff & -diff)//2
            for first, second in zip(outputs[x], outputs[y]):
                value = first ^ second
                if order:
                    assert fold(value, order) == 0
                    assert (fold(value, 2*order) >> order).bit_count() % 2 == 1
                else:
                    assert value.bit_count() % 2 == 1
                stats["cyclic differences"] += 1
    # The sum of the axis and trial histograms has just one nonzero entry.
    combined = [u ^ v for u, v in outputs[start:]]
    assert all(x.bit_count() == 1 for x in combined)
    assert len(set(combined)) == q//2
    assert combined == combined[:q//2]*4


def lifted(p, data, m, truth, stats):
    # Each machine word is a polynomial in X modulo X^q-1, q <= 64.
    images, axis, bad = data
    q = 1 << m
    mask = np.uint64((1 << q)-1)
    width = len(images[0])
    inv = np.argsort(images, axis=1)
    log = log_table(m)
    vector = np.zeros((q, width), dtype=np.uint64)
    shifts = np.empty((2, q, 1), dtype=np.uint64)
    for history, tail in enumerate(product((0, 1), repeat=m)):
        for first in (0, 1):
            bits = (first,)+tail
            x = run_bits(bits)
            state = 0
            for bit in bits:
                state = images[bit][state]
            vector[history, state] ^= np.uint64(1 << log[x % (4*q)])
            for bit in (0, 1):
                delta = (log[run_bits(bits+(bit,)) % (4*q)]-log[x % (4*q)]) % q
                if first:
                    assert shifts[bit, history, 0] == delta
                shifts[bit, history, 0] = delta
    reverse = q-shifts
    updated = np.empty_like(vector)
    initial = m+1
    quotient, offset = divmod(HEIGHT-initial, q)
    samples = power(quotient, POLYS[p] << m)
    last = max(12, initial+offset+q*(samples.bit_length()-1))
    if p == 7:
        last = max(last, initial+(m+7)*q)
    accumulated = np.zeros_like(vector)
    first_seen = {}
    outputs = {}
    cycle = None
    for k in range(initial, last+1):
        if p == 7 and cycle is None:
            key = vector.tobytes()
            if key in first_seen:
                begin = first_seen[key]
                cycle = begin, k-begin
                assert begin <= initial+(m+5)*q and (2*q) % (k-begin) == 0
                assert k-begin == 2*q
                check_cycles(list(outputs.values()), begin-initial, q, stats)
                first_seen.clear()
            else:
                first_seen[key] = k
                table = np.bitwise_xor.reduce(vector, axis=0)
                outputs[k] = int(table[axis]), int(np.bitwise_xor.reduce(table[bad]))
        if k <= 12:
            total = np.bitwise_xor.reduce(vector, axis=0)
            for name, value in (("axis", total[axis]), ("trial", np.bitwise_xor.reduce(total[bad]))):
                expected = fold(truth[p, k, name], q)
                assert int(value) == expected
                stats["target checks"] += q
        if (k-initial) % q == offset and (samples >> ((k-initial)//q)) & 1:
            accumulated ^= vector
        if k == last:
            break
        for bit in (0, 1):
            shifted = ((vector << shifts[bit]) | (vector >> reverse[bit])) & mask
            merged = shifted[:q//2] ^ shifted[q//2:]
            updated[bit::2] = np.take(merged, inv[bit], axis=1)
        vector, updated = updated, vector
    total = np.bitwise_xor.reduce(accumulated, axis=0)
    answer = int(total[axis]), int(np.bitwise_xor.reduce(total[bad]))
    if p == 7:
        assert cycle is not None
        assert answer == outputs[begin+(HEIGHT-begin) % (2*q)]
        print("Seven depth, first cycle height, period, axis/trial", m, *cycle,
              *(hex(x) for x in answer))
    return answer


def pair(first, second, joint):
    a, i, x = first
    b, j, y = second
    n = len(b[0])
    images = [[s*n+t for s in a[bit] for t in b[bit]] for bit in (0, 1)]
    powers, poly = recurrence(image_rows(images), 1)
    mask = sum(1 << (s*n+t) for s in x for t in y)
    single_rows = [(image_rows(a), x), (image_rows(b), y)]
    differences = 0
    for k in range(2, 13):
        value = (powers[k] & mask).bit_count() % 2
        assert value == joint[k]
        separate = []
        for rows, ends in single_rows:
            state = 1
            for _ in range(k):
                state = apply(rows, state)
            separate.append(sum((state >> u) & 1 for u in ends) % 2)
        differences += value != separate[0]*separate[1]
    answer = apply(powers, power(HEIGHT, poly))
    print("Pair dimension, degree, control differences, axis/trial", n*len(a[0]),
          len(powers), differences, (answer >> (i*n+j)) & 1, (answer & mask).bit_count() % 2)


if __name__ == "__main__":
    truth, joint = direct()
    stats = Counter()
    tables = {p: shell(p) for p in POLYS}
    seven_derivative(tables[7])
    for p, data in tables.items():
        previous = ordinary(p, data)
        for m in range(1, 7 if p == 7 else 5):
            current = lifted(p, data, m, truth, stats)
            assert tuple(fold(value, 1 << (m-1)) for value in current) == previous
            previous = current
        print("Deepest axis/trial", p, *(hex(x) for x in previous))
    pair(tables[7], tables[17], joint)
    print(dict(stats))
