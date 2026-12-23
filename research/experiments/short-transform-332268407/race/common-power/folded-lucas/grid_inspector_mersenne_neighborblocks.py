"""Block the small-i part of the neighboring-address summatory screen."""

import resource
from bisect import bisect_left
from collections import defaultdict
from math import gcd, isqrt
from random import Random
from time import process_time

from flint import fmpz

from grid_inspector_mersenne_dyadic import depth, fold_bins
from grid_inspector_mersenne_foldsum import ll
from grid_inspector_mersenne_neighbors import explicit, random_weights
from grid_inspector_mersenne_neighborsum import (
    odd_squarefree,
    packed,
    prefixes,
    score_table,
    small_i,
    summatory,
)
from grid_inspector_mersenne_subset import square_row
from principal_mersenne_parity_blocks import slope


def above(limit, y, q, height, a, count):
    """Half-open integer interval with (y+q*l)(height-a*l) > limit."""
    if height <= 0:
        return 0, 0
    if a == 0:
        first = max(0, (limit // height - y) // q + 1)
        return min(first, count), count
    quadratic = a * q
    linear = q * height - a * y
    disc = linear * linear + 4 * quadratic * (y * height - limit - 1)
    if disc < 0:
        return 0, 0
    root = isqrt(disc)
    low = max(0, -((root - linear) // (2 * quadratic)))
    high = min(count, (linear + root) // (2 * quadratic) + 1)
    if low >= high:
        return 0, 0
    return low, high


class BlockIndex:
    """Cache phase prefixes and arithmetic progressions for one multiplier."""

    def __init__(self, row, spacing=2):
        self.spacing = spacing
        self.row = row
        self.period = len(row) // 2
        self.weights = [row[j] ^ row[j - 1] for j in range(self.period)]
        self.phases = {}
        self.strides = {}

    def line(self, start, size, a, q, c):
        """XOR where the line covers an odd number of heights -1 mod spacing."""
        start %= self.period
        key = start, size, a, q
        cycle = 2 * self.spacing * q
        if key not in self.phases:
            assert start % size == 0 and start + size <= self.period
            items = sorted(
                ((-a * r) % cycle, self.weights[start + r])
                for r in range(size)
                if self.weights[start + r]
            )
            phases, cumulative = [], [0]
            for point, weight in items:
                phases.append(point)
                cumulative.append(cumulative[-1] ^ weight)
            self.phases[key] = phases, cumulative
        phases, cumulative = self.phases[key]
        left = ((self.spacing - 1) * q - c) % cycle
        right = (-q - c) % cycle
        result = (
            cumulative[bisect_left(phases, left)]
            ^ cumulative[bisect_left(phases, right)]
        )
        if left > right:
            result ^= cumulative[-1]
        return result

    def progression(self, y, q, height, a, low, high):
        """Sum over low <= l < high with height-a*l equal to -1 mod spacing."""
        common = gcd(a, self.spacing)
        if (height + 1) % common:
            return 0
        step = self.spacing // common
        if step > 1:
            residue = ((height + 1) // common) * pow(a // common, -1, step)
            low += (residue - low) % step
        if low >= high:
            return 0
        start = (y + q * low) % self.period
        stride = q * step
        count = (high - low + step - 1) // step
        levels = self.strides.setdefault(stride, [self.weights])
        result = 0
        for bit in range(count.bit_length()):
            if bit == len(levels):
                shift = stride << (bit - 1)
                previous = levels[-1]
                levels.append(
                    [
                        value ^ previous[(j + shift) % self.period]
                        for j, value in enumerate(previous)
                    ]
                )
            if (count >> bit) & 1:
                result ^= levels[bit][start]
                start = (start + (stride << bit)) % self.period
        return result

    def block(self, limit, start, size):
        """Sum weights times the parity of the permitted heights below the curve."""
        # slope(o,m,D) approximates 2*o/m with denominator at most D.
        a, q = slope(limit, 2 * start * start, size)
        c = (q * limit) // start
        assert size**3 * limit <= start**3
        assert abs(q * limit - a * start**2) * size <= start**2
        result = self.line(start, size, a, q, c)
        inverse = pow(a, -1, q)
        for residue in {0, q - 1, max(0, q - 2)}:
            r = (c - residue) * inverse % q
            count = (size - 1 - r) // q + 1
            y = start + r
            height = (c - a * r) // q
            # The true floor differs by -1, 0, 1 or 2. Count only permitted crossings.
            for shift in (0, 1, 2):
                level = height + shift
                low, high = above(limit, y, q, level, a, count)
                result ^= self.progression(y, q, level, a, low, high)
                if shift:
                    result ^= self.progression(y, q, level, a, 0, count)
        return result

    def prefix(self, n):
        return self.row[n % len(self.row)]

    def below(self, limit, scale, lower_x=0, lower_y=0):
        """Sum over x*y<=limit with x>lower_x, y>lower_y and y=-1 mod spacing."""
        if (lower_x + 1) * (lower_y + 1) > limit:
            return 0
        # At small scales a direct split costs less than building phase tables.
        if scale <= 4:
            scale = 1
        first = lower_x + 1
        stop = limit // (lower_y + 1) + 1
        t = max(isqrt(limit) // scale, 1 << ((limit.bit_length() + 2) // 3))

        def direct(start, end):
            value = 0
            for x in range(start, end):
                if ((limit // x + 1) // self.spacing) & 1:
                    value ^= self.weights[x % self.period]
            return value

        answer = direct(first, min(t, stop))
        size = 1
        while size < scale**2:
            left = max(first, t * size)
            right = min(stop, 2 * t * size)
            while left < right:
                end = min(right, (left // size + 1) * size)
                if end - left == size and size >= 8:
                    answer ^= self.block(limit, left, size)
                else:
                    answer ^= direct(left, end)
                left = end
            size *= 2
        split = max(first, t * scale**2)
        # Subtract the excluded lower strip just on the x-first portion.
        if (lower_y + 1) // self.spacing & 1:
            answer ^= self.prefix(min(split, stop) - 1) ^ self.prefix(lower_x)
        base = self.prefix(split - 1)
        y = lower_y + 1
        y += (-1 - y) % self.spacing
        for height in range(y, limit // split + 1, self.spacing):
            answer ^= self.prefix(limit // height) ^ base
        return answer


def blocked(x, cutoff, width, by_three, valid, *, scale=None):
    """Replace small_i in the full summatory algorithm, with dyadic scale H."""
    if scale is None:
        scale = 1 << (x.bit_length() // 16)
    assert scale > 0 and scale & (scale - 1) == 0 and scale**2 <= width
    grouped = defaultdict(list)
    for i in valid:
        if i > cutoff:
            break
        grouped[i % width].append(i)
    answer = 0
    for residue, indices in grouped.items():
        index = BlockIndex(by_three[residue])
        for i in indices:
            answer ^= index.below(x // i, scale)
    return answer


def block_checks():
    rng = Random(25710)
    width = 256
    table = [rng.getrandbits(50) for _ in range(width)]
    row = prefixes(table, 3, 4)[1]
    index = BlockIndex(row)
    blocks = visits = 0
    for power in range(9):
        size = 1 << power
        for _ in range(160):
            t = rng.randrange(1, 1 << rng.randrange(1, 29))
            start = t * size
            limit = rng.randrange(1, t**3 + 1)
            expected = 0
            for j in range(start, start + size):
                if j % 4 == 3 and ((limit // j + 1) // 2) & 1:
                    expected ^= table[j % width]
            assert index.block(limit, start, size) == expected
            blocks += 1
            visits += size
    print("Random blocks and individual addresses", blocks, visits)
    checks = 0
    for h in (4, 5, 6):
        width = 1 << h
        by_three = prefixes(table[:width], 3, 4)
        for x in (1, 3, 11, 29, 64, 277, 4095, 4096, 65535):
            cutoff = min(111, x)
            valid = odd_squarefree(cutoff)
            expected = small_i(x, cutoff, width, by_three, valid)
            for scale in (1, 2, 4):
                assert (
                    blocked(x, cutoff, width, by_three, valid, scale=scale) == expected
                )
                checks += 1
    print("Small-i checks versus hyperbola", checks)


def full_screen():
    rng = Random(62841)
    for p in range(9, 22, 2):
        m = (1 << p) - 1
        h = depth(p)
        degree = min(h - 3, (1 + p // 2).bit_length() - 1)
        weights = random_weights(h - 3, rng)
        cutoff = 1 << ((3 * p + 7) // 8)
        start = process_time()
        table = score_table(weights, degree)
        valid = odd_squarefree(max(cutoff, isqrt(m)))
        odd = prefixes(table, 1, 2)
        by_three = prefixes(table, 3, 4)
        score = 0
        for x in (m, m - 1):
            value, _ = summatory(x, cutoff, table, odd, by_three, valid, small=blocked)
            score ^= value
        elapsed = process_time() - start
        expected = packed(explicit(fold_bins(square_row(m), p, h), h, weights, degree))
        assert score == expected
        assert (score == 0) == bool(ll(p)) == bool(fmpz(m).is_prime())
        print(
            "p, cutoff, pass, total CPU ms",
            p,
            cutoff,
            score == 0,
            round(1000 * elapsed, 3),
        )


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (6, 7))
    start = process_time()
    block_checks()
    full_screen()
    print("Replay CPU seconds", process_time() - start)
