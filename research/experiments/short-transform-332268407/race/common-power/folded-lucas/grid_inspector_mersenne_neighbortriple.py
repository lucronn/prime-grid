"""Evaluate the neighbor field sum via three restricted hyperbolas per small coordinate."""

import resource
from math import isqrt
from random import Random
from time import process_time

from flint import fmpz

from grid_inspector_mersenne_dyadic import depth, fold_bins
from grid_inspector_mersenne_foldsum import ll
from grid_inspector_mersenne_neighborblocks import BlockIndex
from grid_inspector_mersenne_neighbors import explicit, random_weights
from grid_inspector_mersenne_neighborsum import odd_squarefree, packed, score_table
from grid_inspector_mersenne_subset import square_row


def periodic_prefix(weights):
    """A full second copy makes the XOR prefix periodic even for odd total weight."""
    row = []
    total = 0
    for _ in range(2):
        for weight in weights:
            total ^= weight
            row.append(total)
    assert not total and not weights[0]
    return row


def scale_for(limit, max_scale):
    return min(max_scale, 1 << ((limit.bit_length() - 1) // 6))


class TripleCount:
    """Reuse three phase tables across all positive square dilations."""

    def __init__(self, m, step_weights):
        self.weights = step_weights
        self.width = len(step_weights)
        self.max_scale = 1 << min(
            (m.bit_length() - 1) // 9, (self.width.bit_length() - 1) // 2
        )
        self.valid = odd_squarefree(isqrt(m))
        row = periodic_prefix(step_weights)
        by_three = periodic_prefix([int(j % 4 == 3) for j in range(self.width)])
        self.step_by_three = BlockIndex(row, spacing=4)
        self.step_by_odd = BlockIndex(row)
        self.three_by_odd = BlockIndex(by_three)

    def triple(self, bound):
        """Split a*j*k<=bound at the first coordinate below the cube root."""
        cutoff = int(fmpz(bound).root(3))
        score = 0
        for small in range(1, cutoff + 1, 2):
            limit = bound // small
            scale = scale_for(limit, self.max_scale)
            # a small, any j,k.
            score ^= self.step_by_three.below(limit, scale)
            # j small, a above cutoff.
            if small % 4 == 3:
                score ^= self.step_by_odd.below(limit, scale, lower_y=cutoff)
            # k small, a and j both above cutoff.
            weight = self.weights[small % self.width]
            if weight and self.three_by_odd.below(limit, scale, cutoff, cutoff):
                score ^= weight
        return score

    def summatory(self, x):
        value = 0
        for t in self.valid:
            if t * t > x:
                break
            value ^= self.triple(x // (t * t))
        return value


def step_weights(table):
    """Use the step k in place of the column length ij for the final difference."""
    width = len(table)
    steps = [0] * width
    for k in range(1, width, 2):
        steps[k] = table[pow(-k, -1, width)]
    return steps


def evaluate(m, table):
    count = TripleCount(m, step_weights(table))
    return count.summatory(m) ^ count.summatory(m - 1)


def check_rectangles():
    rng = Random(14723)
    checks = 0
    for spacing in (2, 4):
        weights = [rng.getrandbits(50) if k % 2 else 0 for k in range(256)]
        index = BlockIndex(periodic_prefix(weights), spacing)
        for _ in range(80):
            n = rng.randrange(1, 1 << 19)
            a = rng.randrange(isqrt(n) + 1)
            b = rng.randrange(isqrt(n) + 1)
            expected = 0
            for x in range(a + 1, n // (b + 1) + 1):
                if (((n // x + 1) // spacing) ^ ((b + 1) // spacing)) & 1:
                    expected ^= weights[x % len(weights)]
            for scale in (1, 8, 16):
                assert index.below(n, scale, a, b) == expected
                checks += 1
    print("Clipped weighted rectangles", checks)


def check_totals():
    rng = Random(128886)
    limit = 4097
    weights = [rng.getrandbits(50) if k % 2 else 0 for k in range(32)]
    counter = TripleCount(limit, weights)
    delta = [0] * (limit + 1)
    for i in range(1, limit + 1, 2):
        if any(i % (t * t) == 0 for t in range(3, isqrt(i) + 1, 2)):
            continue
        for j in range(3, limit // i + 1, 4):
            for k in range(1, limit // (i * j) + 1, 2):
                delta[i * j * k] ^= weights[k % len(weights)]
    checks = expected = 0
    for x in range(1, limit + 1):
        expected ^= delta[x]
        if x <= 128 or x % 41 == 0 or x >= 4095:
            assert counter.summatory(x) == expected
            checks += 1
    print("Literal summatory comparisons", checks)


def run():
    rng = Random(32911)
    for p in range(9, 24, 2):
        m = (1 << p) - 1
        h = depth(p)
        weights = random_weights(h - 3, rng)
        degree = min(h - 3, (1 + p // 2).bit_length() - 1)
        start = process_time()
        table = score_table(weights, degree)
        result = evaluate(m, table)
        intermediate = process_time()
        bins = fold_bins(square_row(m), p, h)
        expected = packed(explicit(bins, h, weights, degree))
        end = process_time()
        assert result == expected
        if p == 23:
            # Exercise larger phase blocks through the full calculation.
            forced = TripleCount(m, step_weights(table))
            forced.max_scale = 8
            assert forced.summatory(m) ^ forced.summatory(m - 1) == expected
            assert forced.step_by_three.phases
        assert (result == 0) == bool(ll(p)) == bool(fmpz(m).is_prime())
        print(
            "p, score, triple and row ms",
            p,
            result,
            round(1000 * (intermediate - start), 3),
            round(1000 * (end - intermediate), 3),
        )
    start = process_time()
    assert not sum(ll(23) for _ in range(10000))
    print("Average LL p=23 microseconds", 100 * (process_time() - start))


def target():
    p = 334424399
    # First Y=M, a=1, before any block steps.
    first_loop = (p - 1) // 2 - (p - 1) // 9 - 1
    print(
        "Inspector exponent and log2 lower bound for direct odd k at a=1", p, first_loop
    )
    print(
        "Table, main work and squarefree exponents",
        2 * depth(p),
        5 * p / 9,
        (p - 1) // 2,
    )


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (8, 9))
    start = process_time()
    check_rectangles()
    check_totals()
    run()
    target()
    print("CPU seconds", process_time() - start)
