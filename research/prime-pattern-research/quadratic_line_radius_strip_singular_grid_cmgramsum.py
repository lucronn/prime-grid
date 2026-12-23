"""Sparse joins on normalized fourth roots, checked against closed walks and norms."""
from collections import Counter, defaultdict
from functools import cache
from itertools import product
from math import comb, log, log2
from typing import NamedTuple

from quadratic_line_radius_strip_singular_grid_cmcycle import (
    closed_walks, graph, mobius, shift, valuation,
)
from quadratic_line_radius_strip_singular_grid_cmfivebranch import START, step
from quadratic_line_radius_strip_singular_grid_cmgram import constants


class Endpoint(NamedTuple):
    x: int
    residue: int
    root: int


def palindrome(half, odd):
    return half+((0,) if odd else ())+half[::-1]


def closed(rows, word):
    position = 0
    for sign in word:
        position = rows[position][sign][0]
    source = position
    exponent = 0
    for sign in word:
        position, jump = rows[position][sign]
        exponent += jump
    assert source == position
    return source, exponent % (2*len(rows))


def endpoints(rows, length, logs):
    size = len(rows)
    width = 2*size
    linear, _, scale = constants(size)
    result = []
    for half in product((0, 1), repeat=length//2):
        position, label = closed(rows, palindrome(half, length % 2))
        x = scale*position*pow(1+linear*position, -1, size) % size
        adjusted = (label-2*logs[(1+20*x*x) % (4*width)]) % width
        assert adjusted % 2 == 0
        result.append(Endpoint(x, adjusted % 4, pow(5, adjusted//4, width)))
    return result


def matched_keys(first, second, m, target, width, stats):
    """Group equal keys, retaining their quotients for the final moments."""
    base = 1 << m
    modulus = base*base
    points = defaultdict(list)
    lines = defaultdict(list)
    for i, e in enumerate(first):
        points[e.root*e.x % base].append((i, e))
    for j, e in enumerate(second):
        lines[e.x % base].append((j, e))
    for u0, left in points.items():
        for y0, right in lines.items():
            table = defaultdict(list)
            matches = defaultdict(list)
            for i, (x, residue, a) in left:
                high, low = divmod((a-1)//4+5*a*x*y0, modulus)
                table[residue, low].append((i, high, a*x//base))
                stats["keys"] += 1
            for j, (y, residue, b) in right:
                required = (target-residue) % 4
                c = pow(5, (target-residue-required)//4, width)
                offset = (c*pow(b, -1, width) % width-1)//4
                high, low = divmod(offset-5*u0*(y-y0), modulus)
                stats["keys"] += 1
                if (required, low) in table:
                    matches[required, low].append((j, high, y//base))
            for key, entries in matches.items():
                yield table[key], entries


def sparse_join(first, second, m, target, width, stats):
    for points, lines in matched_keys(first, second, m, target, width, stats):
        for i, _, _ in points:
            for j, _, _ in lines:
                yield i, j


@cache
def moment_plan(bits):
    """Newton expansion of X^u and reflected evaluation at T^(5y)."""
    size = 1 << bits
    orders = [0]
    for r in range(1, size):
        order = orders[-1]+(r & -r)
        if order >= size:
            break
        orders.append(order)
    length = len(orders)
    left = [[1]+[0]*(length-1)]
    right = []
    for i in range(size):
        if i:
            previous = left[-1]
            left.append([shift(w, r, size) ^ (previous[r-1] if r else 0)
                         for r, w in enumerate(previous)])
        row = [1]
        for r in range(length-1):
            row.append(shift(row[-1], -5*i % size, size) ^ shift(row[-1], -r % size, size))
        right.append(row)
    for r, order in enumerate(orders):
        assert min(valuation(row[r], size) for row in right) == order
    return left, right, sum(size-order for order in orders)


def moment_sum(points, lines, bits):
    left, right, _ = moment_plan(bits)
    size = 1 << bits
    def reduce_side(records, table):
        result = [0]*len(table[0])
        for _, power, coordinate in records:
            for r, coefficient in enumerate(table[coordinate % size]):
                result[r] ^= shift(coefficient, power % size, size)
        return result
    p = reduce_side(points, left)
    q = reduce_side(lines, right)
    return sum((a & b).bit_count() for a, b in zip(p, q)) % 2


def rank_check(bits):
    size = 1 << bits
    _, _, predicted = moment_plan(bits)
    pivots = {}
    for u in range(size):
        for a in range(size):
            row = sum(1 << (size*y+(a+5*u*y) % size) for y in range(size))
            while row:
                high = row.bit_length()-1
                if high not in pivots:
                    pivots[high] = row
                    break
                row ^= pivots[high]
    assert len(pivots) == predicted
    for trial in range(16):
        points = [(i, i*i+trial, 3*i+1) for i in range(1+(5*trial+3) % size)]
        lines = [(j, j**3+j, 7*j+trial) for j in range(1+(9*trial+2) % size)]
        raw = sum((a-b+5*u*y) % size == 0
                  for _, a, u in points for _, b, y in lines)
        assert moment_sum(points, lines, bits) == raw % 2
    return predicted


def check_moments(first, second, m, width, reference, stats):
    bits = (width//(4 << (2*m))).bit_length()-1
    if bits > 3:
        return
    for target in range(0, width, 2):
        result = naive = 0
        for points, lines in matched_keys(first, second, m, target, width, stats):
            result ^= moment_sum(points, lines, bits)
            naive ^= len(points)*len(lines) % 2
            stats["blocks"] += 1
        assert result == (reference >> target) & 1
        stats["slots", bits] += 1
        stats["counts only"] += result != naive


def exponent(a, b, root, logs):
    width = len(logs)
    return (a+b+logs[pow(root, 4, 4*width)]) % width


def check_pair(first, second, m, logs, stats):
    width = len(logs)
    base = 1 << m
    low = 4*base*base
    for x, r, a in first:
        for y, s, b in second:
            u = a*x
            u0, y0 = u % base, y % base
            root = b*(a+20*u*y)
            full = exponent(r, s, root, logs)
            c = pow(5, (full-r-s)//4, width)
            offset = (c*pow(b, -1, width) % width-1)//4
            assert ((a-1)//4+5*u*y-offset) % (width//4) == 0
            left = 1+20*x*y0
            right = 1+20*(x % base)*y
            origin = 1+20*(x % base)*y0
            assert (root*origin-a*b*left*right) % low == 0
            short = b*(a+20*(u*y0+u0*(y-y0)))
            bad = b*(a+20*(u*y0+u0*y))
            short_label = exponent(r, s, short, logs)
            assert (full-short_label) % low == 0
            stats["pairs"] += 1
            stats["extra bit"] += (full-short_label) % (2*low) != 0
            stats["omitted origin"] += (full-exponent(r, s, bad, logs)) % low != 0


def divisor_check(n):
    """At the cube-root budget test both the divisor bound and primewise majorant."""
    remaining = n
    increments = []
    tau = 1
    prime = 2
    while remaining > 1:
        if prime*prime > remaining:
            prime = remaining
        power = 0
        while remaining % prime == 0:
            power += 1
            remaining //= prime
            increments.append((log((power+1)/power)/log(prime), prime))
        if power:
            assert 2*(power+1)**3 <= comb(power+15, 15)
            tau *= power+1
        prime += 1
    d = 1
    parts = Counter()
    for _, prime in sorted(increments, reverse=True):
        if (d*prime)**3 > n:
            break
        d *= prime
        parts[prime] += 1
    cost = 1
    for power in parts.values():
        cost *= power+1
    assert tau <= 8*cost**3
    return tau


def tree_labels(k, logs, stats):
    nodes = [START]
    for _ in range(k):
        nodes = [step(node, sign) for node in nodes for sign in (1, -1)]
    counts = Counter(node[2] for node in nodes)
    result = Counter()
    for x, count in counts.items():
        n = (8 << (2*k))-x*x
        assert 2*count <= divisor_check(n)
        result[logs[x*x % (4*len(logs))]] += count
        stats["tree labels"] += 1
    return result


def run(depths):
    stats = Counter()
    moment_stats = Counter()
    for h in depths:
        width = 2 << h
        logs = {pow(5, i, 4*width): i for i in range(width)}
        n = 2*h+3
        k = n//2
        labels = tree_labels(k, logs, stats)
        cone = graph(h)
        reference = 0
        for half in product((0, 1), repeat=k):
            # The original cone orders its two letters oppositely.
            word = tuple(1-sign for sign in palindrome(half, True))
            _, label = closed(cone, word)
            reference ^= 1 << label
        if h <= 5:
            even = sum(1 << j for j in range(0, width, 2))
            assert reference == closed_walks(cone, n)[n] & even
        rows = mobius(h)
        for p in (h+h%2, h+h%2+2):
            first = endpoints(rows, p, logs)
            second = endpoints(rows, n-p, logs)
            assert len(first)*len(second) == 1 << k
            stats["input records"] += len(first)+len(second)
            for m in range(h//2):
                low = 4 << (2*m)
                check_pair(first, second, m, logs, stats)
                actual = Counter()
                for target in range(0, low, 2):
                    hits = 0
                    for i, j in sparse_join(first, second, m, target, width, stats):
                        x, r, a = first[i]
                        y, s, b = second[j]
                        label = exponent(r, s, a*b*(1+20*x*y), logs)
                        assert label % low == target
                        actual[label] += 1
                        hits += 1
                    assert hits == sum(labels[j] for j in range(target, width, low))
                    stats["target prefixes"] += 1
                    stats["survivors"] += hits
                    stats["unfiltered"] += 1 << k
                assert actual == labels
                answer = sum(1 << j for j, count in actual.items() if count % 2)
                assert answer == reference
                stats["trace slots"] += width//2
                check_moments(first, second, m, width, reference, moment_stats)
    print("Depths", list(depths), dict(stats))
    print("Moments", dict(moment_stats))
    return stats


def price():
    k = 166490646
    m = k//6+150
    log_z = k-2*m
    alpha = (2*k+3)/log_z
    keys = 1+k//2+m
    matches = alpha+1+log_z+17*log2(1+log_z*log(2))
    assert 2**(alpha+1) < 17 and matches < keys
    print("Target m, log2 Z, alpha, log2 keys, upper log2 matches",
          m, log_z, alpha, keys, matches)


if __name__ == "__main__":
    for integer in range(1, 1025):
        divisor_check(integer)
    results = run(range(3, 7))+run(range(7, 10))
    print("Total", dict(results))
    print("Final ranks", [rank_check(bits) for bits in range(1, 7)])
    price()
