"""Exact low-address lifting, geometric projections and high-carry controls."""

from collections import Counter
from functools import cache
from math import gcd, isqrt
from typing import NamedTuple

from quadratic_line_radius_bilateral import address, euler_power, positive_parity, section
from quadratic_line_radius_code import CircleField


ORDER = 65537


class Run(NamedTuple):
    width: int
    first: int  # L times the starting odd multiplier
    step: int   # L times the ordinary seed step
    count: int
    initial_position: int
    position_step: int
    beta_log: int

    def multiplier(self, s):
        return self.first + 2*self.step*s

    def weight(self, s, i):
        return (i + self.beta_log*(self.initial_position + self.position_step*s)) % ORDER

    def stride(self, modulus):
        return 2*modulus // gcd(2*modulus, self.step)


def roots(run):
    i = -(run.width//2)
    return [(s, i, address(run.multiplier(s)*(1+4*i)), run.weight(s, i))
            for s in range(min(run.count, run.stride(1)))]


def correction(d, b, e, m, h, j):
    shift = d*j + e*b*h + 4*m*e*h*j
    return d*b*shift + 2*m*shift*shift


def lift(run, nodes, m, digit):
    stride = run.stride(m)
    next_stride = run.stride(2*m)
    e = run.step*stride//(2*m)
    children = []
    for s, i, carry, weight in nodes:
        d = run.multiplier(s)
        for h in range(next_stride//stride):
            next_s = s + stride*h
            if next_s >= run.count:
                continue
            j = (digit + carry + e*h) & 1
            delta = correction(d, 1+4*i, e, m, h, j)
            assert (carry + delta) % 2 == digit
            next_weight = weight + m*j + run.beta_log*run.position_step*stride*h
            children.append((next_s, i+m*j, (carry+delta)//2, next_weight % ORDER))
    return children


def wide_checks():
    stats = Counter()
    n, k, wheel = 65536, 56, 7
    x = 1 << (2*k+1)
    bits = k - wheel.bit_length() - 2*(n-1).bit_length() - 10
    modulus = next(p for p in range(2**bits-1, 0, -1) if all(p % j for j in range(2, 128)))
    assert bits == 11 and modulus == 2039
    start = (isqrt(x // (2*n*wheel)**2) + 1) | 1
    for j0, step, v0, q, count in ((29, 11, 0, 1, 128), (1800, -13, 0, 1, 128),
                                    (13, 8, 2, 3, 42), (32, 512, 1, 7, 4),
                                    (29, 0, 0, 1, 128)):
        run = Run(n, wheel*(start+2*j0), wheel*step, count, v0, q, 13)
        slope = step * pow(q, -1, modulus) % modulus
        intercept = (j0 - slope*v0) % modulus
        for s in range(count):
            assert v0 + q*s < 128
            assert (intercept + slope*(v0+q*s)) % modulus == j0 + step*s
            d = run.multiplier(s)
            assert x*d*d*(4*n-1)**2 < 4*(x-1)**2 < x*d*d*(4*n)**2
        for w in (1, -3, 48029):
            target = address(w)
            nodes = roots(run)
            for depth in range(17):
                m = 1 << depth
                stride = run.stride(m)
                e = run.step*stride//(2*m)
                assert len(nodes) == min(count, stride)
                stats["nodes"] += len(nodes)
                for s, i, carry, weight in nodes:
                    d = run.multiplier(s)
                    for h, seed in enumerate(range(s, count, stride)):
                        residue = w * pow(run.multiplier(seed), -1, 4*m) % (4*m)
                        if residue % 4 != 1:
                            residue = -residue
                        assert (residue-1)//4 % m == i % m
                        stats["direct inversions"] += 1
                        for j in {0, n//m-1}:
                            actual = address(run.multiplier(seed)*(1+4*(i+m*j)))
                            lifted = carry + correction(d, 1+4*i, e, m, h, j)
                            assert actual == (target % m) + m*lifted
                            exponent = weight + m*j + run.beta_log*q*stride*h
                            assert run.weight(seed, i+m*j) == exponent % ORDER
                            stats["endpoint carries and weights"] += 1
                if m < n:
                    nodes = lift(run, nodes, m, (target//m) % 2)
    print("full-width checks", dict(stats))


field = CircleField()


@cache
def tag(exponent):
    return field.power(field.alpha, exponent % ORDER)


@cache
def geometric(step, length):
    if step % ORDER == 0:
        return length % 2
    return field.mul(1 ^ tag(step*length), field.inverse(1 ^ tag(step)))


def toggle(poly, index, value):
    poly[index] = poly.get(index, 0) ^ value
    if not poly[index]:
        del poly[index]


def low_fiber(run, m, nodes, stats):
    stride = run.stride(m)
    e = run.step*stride//(2*m)
    run_power = run.beta_log*run.position_step*stride
    poly, missing = {}, {}
    projection = 0
    for s, i, carry, weight in nodes:
        d, b = run.multiplier(s), 1 + 4*i
        length = len(range(s, run.count, stride))
        projection ^= field.mul(tag(weight), geometric(run_power, length))
        for h in range(length):
            for j in range(run.width//m):
                value = tag(weight + h*run_power + j*m)
                high = carry + correction(d, b, e, m, h, j)
                toggle(poly, high, value)
                shift = d*j + e*b*h
                toggle(missing, carry + d*b*shift + 2*m*shift*shift, value)
    stats["changed high polynomials without mixed term"] += missing != poly
    return poly, field.mul(projection, geometric(m, run.width//m))


def toy(run, k, tape, stats):
    x = 1 << (2*k+1)
    top = x//8 - 1
    direct = {}
    answer = 0
    for s in range(run.count):
        for i in range(-run.width//2, run.width//2):
            product = run.multiplier(s)*(1+4*i)
            power = address(product)
            value = tag(run.weight(s, i))
            toggle(direct, power, value)
            label = (x-1)**2 - x*product*product
            if positive_parity(label):
                answer ^= value
            stats["positive-point comparisons"] += 1
    distinct = len(direct) == run.count*run.width
    stats["distinct-support runs"] += distinct
    stats["weighted runs"] += 1
    m, level = 1, [roots(run)]
    while True:
        exact = collapsed = dropped = 0
        for residue, nodes in enumerate(level):
            poly, projected = low_fiber(run, m, nodes, stats)
            expected = {power//m: value for power, value in direct.items() if power % m == residue}
            assert poly == expected
            subtotal = 0
            check = 0
            for high, value in poly.items():
                check ^= value
                if (tape >> (top - residue - m*high)) & 1:
                    subtotal ^= value
            assert check == projected
            stats["fibers"] += 1
            stats["zero projected with nonzero polynomial"] += not projected and bool(poly)
            stats["zero projected with nonzero contribution"] += not projected and bool(subtotal)
            exact ^= subtotal
            if projected:
                dropped ^= subtotal
            if (tape >> (top-residue)) & 1:
                collapsed ^= projected
        assert exact == answer
        stats["scalars"] += 1
        stats["wrong ignoring carry"] += collapsed != answer
        stats["wrong deleting zero projections"] += dropped != answer
        stats["wrong deletion on distinct support"] += distinct and dropped != answer
        if m == run.width:
            break
        level = [lift(run, nodes, m, digit) for digit in (0, 1) for nodes in level]
        m *= 2


def checks():
    stats = Counter()
    euler = euler_power(1 << 19)
    for k in (4, 5):
        x = 1 << (2*k+1)
        tape = section(euler, x, x*(x//8-1) + 5*x//8 - 1)
        for n in (2, 4, 8):
            for first in range(1, 12, 2):
                for step in (-2, -1, 0, 1, 2):
                    count = 0
                    while count < 4:
                        d = first + 2*step*count
                        if not 1 <= d <= 11 or x*(d*(2*n-1))**2 >= (x-1)**2:
                            break
                        count += 1
                    if count >= 2:
                        for beta_log in (0, 1, 3, 7):
                            toy(Run(n, first, step, count, 2, 3, beta_log), k, tape, stats)
    assert stats["wrong ignoring carry"] and stats["wrong deleting zero projections"]
    assert stats["changed high polynomials without mixed term"]
    print("toy checks", dict(stats))


if __name__ == "__main__":
    wide_checks()
    checks()
