"""Exact projections of the ternary path count using small binary linear maps."""
from pathlib import Path
from math import isqrt
import json
import sys


def multiply(x, y):
    """Carryless polynomial product."""
    if x.bit_count() > y.bit_count():
        x, y = y, x
    result = 0
    while x:
        bit = x & -x
        result ^= y << (bit.bit_length() - 1)
        x ^= bit
    return result


def reduce_polynomial(x, relation):
    while x.bit_length() >= relation.bit_length():
        x ^= relation << (x.bit_length() - relation.bit_length())
    return x


def power_of_shift(height, relation):
    value = 1
    for bit in bin(height)[2:]:
        value = multiply(value, value)
        if bit == "1":
            value <<= 1
        value = reduce_polynomial(value, relation)
    return value


def character(odd, precision):
    """(1+u)^j, where odd = ±5^j, to the requested u-adic precision."""
    target = odd if odd % 4 == 1 else -odd
    current = 1
    power = 5
    answer = 1
    digit = 1
    mask = (1 << precision) - 1
    while digit < precision:
        if (current - target) & (4 * digit):
            current *= power
            answer ^= answer << digit
            answer &= mask
        digit *= 2
        power = power * power % (4 * (1 << (precision - 1).bit_length()))
    assert (current - target) % (4 * digit) == 0
    return answer


def next_state(state, sign, modulus):
    a, b = state
    inv = pow(1 + sign * a, -1, modulus)
    return 2 * sign * b * inv % modulus, (1 - 4 * inv) % modulus


class Projection:
    def __init__(self, gap, extra=0):
        self.gap = gap
        r = 3
        while (1 << (r - 2)) - r + 1 < gap:
            r += 1
        self.r = r + extra
        modulus = 1 << self.r
        self.precision = gap + self.r - 1
        self.mask = (1 << gap) - 1
        states = [(2 * s % modulus, -3 % modulus) for s in (1, -1)]
        index = {state: i for i, state in enumerate(states)}
        self.edges = []
        for state in states:
            children = []
            for s in (1, -1):
                child = next_state(state, s, modulus)
                if child not in index:
                    index[child] = len(states)
                    states.append(child)
                weight = character(1 + s * state[0], self.precision)
                children.append((index[child], weight))
            self.edges.append(children)
        self.states = states
        # First representatives split into smaller classes one bit at a time.
        self.parent = [None] * len(states)
        for level in range(2, self.r):
            mod = 1 << level
            first = {}
            for i, (a, b) in enumerate(states):
                key = a % mod, b % mod
                prior = first.setdefault(key, i)
                if prior != i:
                    self.parent[i] = prior, level - 1
        assert all(self.parent[1:]) and self.parent[1] == (0, 1)

    def pack(self, values):
        # A constant and scaled differences along the tree, each mod u^gap.
        result = values[0] & self.mask
        for i in range(1, len(values)):
            prior, scale = self.parent[i]
            delta = values[i] ^ values[prior]
            assert delta % (1 << scale) == 0
            result |= ((delta >> scale) & self.mask) << (i * self.gap)
        return result

    def unpack(self, code):
        values = [code & self.mask]
        for prior, scale in self.parent[1:]:
            code >>= self.gap
            values.append(values[prior] ^ ((code & self.mask) << scale))
        return values

    def advance(self, code):
        values = self.unpack(code)
        next_values = []
        for edges in self.edges:
            (left, lw), (right, rw) = edges
            entry = multiply(lw, values[left]) ^ multiply(rw, values[right])
            assert entry % 2 == 0
            next_values.append(entry >> 1)
        return self.pack(next_values)

    def initial(self):
        return self.pack([character(a + b, self.precision) for a, b in self.states])

    def run(self, height):
        # Use the first linear dependence of the orbit, verified on every coordinate.
        basis, orbit = {}, []
        current = self.initial()
        while True:
            reduced, label = current, 1 << len(orbit)
            while reduced:
                pivot = reduced.bit_length()
                if pivot not in basis:
                    basis[pivot] = reduced, label
                    break
                vector, combination = basis[pivot]
                reduced ^= vector
                label ^= combination
            if not reduced:
                break
            orbit.append(current)
            current = self.advance(current)
        assert len(orbit) <= self.gap * len(self.states)
        weights = power_of_shift(height - 1, label)
        answer = 0
        for i, vector in enumerate(orbit):
            if weights >> i & 1:
                answer ^= vector
        values = self.unpack(answer)
        return (values[0] ^ values[1]) >> 1, label


def project(h, d, extra=0):
    """Return the short periodic table of classes with odd totals."""
    gap = d - h
    assert d > h > 0 and d & (d - 1) == 0
    op = Projection(gap, extra)
    normalized, relation = op.run(h)
    assert normalized & 1
    period = 1 << (gap - 1).bit_length()
    table = 0
    for i in range(gap):
        if normalized >> i & 1:
            degree = period - gap + i
            table ^= sum(1 << j for j in range(period) if j & degree == j)
    return dict(p=2*h + 3, height=h, classes=d, gap=gap, precision_bits=op.r,
                states=len(op.states), recurrence_degree=relation.bit_length() - 1,
                relation=hex(relation), normalized=hex(normalized), period=period,
                table=hex(table), odd_classes=table.bit_count() * (d // period))


def main():
    d = 1 << 28
    rows = []
    for gap in (1, 3, 18, 23, 33, 38, 99):
        row = project(d - gap, d)
        p = row["p"]
        row["exponent_prime"] = all(p % i for i in range(2, isqrt(p) + 1))
        rows.append(row)
    path = Path(__file__).with_name("project.json")
    if sys.argv[1:] == ["--record"]:
        with path.open("w") as out:
            json.dump(rows, out, indent=2)
            out.write("\n")
    assert rows == json.loads(path.read_text())
    print(rows)


if __name__ == "__main__":
    main()
