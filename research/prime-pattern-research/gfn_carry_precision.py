"""Exact carry transfer, visible-digit prediction and Weil-bound margins."""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import comb

import numpy as np

from gfn_carry_period import is_prime, phase


def margins():
    length = 1 << 23
    base = 1 << 39
    assert 2 + 40*length < 1 << 29
    assert 1-Fraction(117, 100)*Fraction(base//12, base) < Fraction(91, 100)
    assert Fraction(91, 100) + Fraction(8, base) < Fraction(92, 100)
    assert Fraction(92, 100)**10 < Fraction(1, 2)
    assert length//20 > 300 and 39*length > 300
    # Each group condition has at most B digit intervals before normalization.
    restriction = 1+130*(29+40+40)
    assert restriction == 14171
    norm = 1+Fraction(400, 314)*(1+320*Fraction(7, 10))
    assert norm**5 < 1 << 41
    assert restriction + 2*Fraction(41, 5)*length + 3*length - 39*length//2 < -300
    assert restriction + 29 + 3*length - 39*length//2 < -300
    assert length//20 > restriction+310
    error = length * (Fraction(9, 1 << 160) + Fraction(1, 1 << 290))
    assert 4*error + Fraction(2, 1 << 300) < Fraction(1, 1 << 130)
    for missing in (1, 2, 3):
        second = Fraction(1, base**missing) + Fraction(1, 1 << 130)
        fixed = float(second)**0.5/2
        adaptive = float(comb(length, missing)*second)**0.5/2
        print("Missing, fixed and adaptive advantage caps", missing, fixed, adaptive)
    for width, hidden, count in ((1, 130, 3*length//4), (4, 30, length//4)):
        second = Fraction(1, 1 << (width*hidden)) + Fraction(1, 1 << 130)
        ratio = Fraction(comb(length, hidden), comb(count, hidden))
        print("Group width, fixed and adaptive advantage caps", width,
              float(second)**0.5/2, float(second*ratio)**0.5/2)
    ratio = Fraction(comb(length, 49), comb(length//4, 49))
    second = Fraction(1, 1 << 132) + Fraction(1, 1 << 130)
    print("64-bit checksum, adaptive advantage cap", float(second*ratio)**0.5/2)


def transfer(base, length):
    step = np.zeros((3, 3), dtype=object)
    for c in range(3):
        for digit in range(base):
            step[c, (3*digit+c)//base] += (-1)**c
    power = np.linalg.matrix_power(step, length)
    return sum(power[c, 2-c] for c in range(3))


def tree(signs, count):
    """Best correct count for a deterministic decision tree using whole digits."""
    base = signs.shape[0]

    @lru_cache(None)
    def visit(state):
        if state.count(-1) == count:
            rows = signs[tuple(slice(None) if d == -1 else d for d in state)]
            return (int(np.count_nonzero(rows))+abs(int(rows.sum())))//2
        return max(sum(visit(state[:i]+(digit,)+state[i+1:]) for digit in range(base))
                   for i, entry in enumerate(state) if entry == -1)

    return visit((-1,)*signs.ndim)


def check_prediction(signs, missing, stats):
    size = signs.size
    base = signs.shape[0]
    fill = base**missing
    best = sum_squares = 0
    for hidden in combinations(range(signs.ndim), missing):
        rows = np.moveaxis(signs, hidden, range(missing)).reshape(fill, -1)
        sums = rows.sum(axis=0)
        positives = (rows == 1).sum(axis=0)
        negatives = fill - positives
        assert np.array_equal(sums, positives-negatives)
        squares = int(sums @ sums)
        assert squares == size*fill - 4*int(positives @ negatives)
        correct = int(np.maximum(positives, negatives).sum())
        assert (2*correct-size)**2 * fill <= size*squares
        best = max(best, correct)
        sum_squares += squares
        stats["fixed sets"] += 1
    if size < 300:
        optimal = tree(signs, missing)
        assert optimal >= best
        assert (2*optimal-size)**2 * fill <= size*sum_squares
        stats["trees"] += 1
        stats["adaptive gains"] += optimal > best


def adaptive_bias(states, missing):
    """Maximum signed excess, vectorized over free high parts in dimension zero."""
    if states.ndim == missing+1:
        return np.abs(states.reshape(len(states), -1).sum(axis=1))
    choices = []
    for axis in range(1, states.ndim):
        branches = np.moveaxis(states, axis, 1)
        merged = branches.reshape((-1, *branches.shape[2:]))
        with_choice = adaptive_bias(merged, missing).reshape(branches.shape[:2])
        choices.append(with_choice.sum(axis=1))
    return np.maximum.reduce(choices)


def low_groups(words, group, stats):
    length = words.ndim
    base = words.shape[0]
    split = words.reshape((base//group, group)*length)
    packed = np.moveaxis(split, range(0, 2*length, 2), range(length))
    states = packed.reshape((-1,)+(group,)*length)
    moments = {}
    for missing in range(1, length+1):
        squares = 0
        best = 0
        for chosen in combinations(range(1, length+1), missing):
            sums = states.sum(axis=chosen)
            squares += int((sums*sums).sum())
            best = max(best, int(np.abs(sums).sum()))
        moments[missing] = squares
        excess = int(adaptive_bias(states, missing).sum())
        assert excess >= best
        if group == base and words.size < 300:
            assert excess == 2*tree(words, missing)-words.size
        stats["group trees"] += 1
        stats["group gains"] += excess > best
        for k in range(1, missing+1):
            assert excess**2*comb(missing, k)*group**k <= words.size*moments[k]
            stats["subset bounds"] += 1


def checksum_trees(words, modulus, stats):
    """The decision tree knows the checksum before the first digit query."""
    labels = (np.arange(words.size) % modulus).reshape(words.shape)
    masked = [np.where(labels == c, words, 0) for c in range(modulus)]
    moments = {}
    for missing in (1, 2):
        total = Fraction(0)
        for hidden in combinations(range(words.ndim), missing):
            fill = words.shape[0]**missing
            rows = np.moveaxis(words, hidden, range(missing)).reshape(fill, -1)
            classes = np.moveaxis(labels, hidden, range(missing)).reshape(fill, -1)
            fixed = (classes-classes[0]) % modulus
            assert np.all(fixed == fixed[:, :1])
            for tag in np.unique(fixed):
                block = rows[fixed[:, 0] == tag]
                sums = block.sum(axis=0)
                total += Fraction(int(sums @ sums), len(block)*words.size)
        moments[missing] = total
        correct = sum(tree(row, missing) for row in masked)
        bias = Fraction(2*correct-words.size, words.size)
        for count in range(1, missing+1):
            assert bias**2*comb(missing, count) <= moments[count]
            stats["checksum bounds"] += 1
        stats["checksum trees"] += 1
        stats["checksum perfect"] += correct == words.size


def panel():
    stats = Counter()
    for length, stop in ((2, 64), (4, 16), (8, 4)):
        for base in range(2, stop+1, 2):
            if base % 3 == 0:
                continue
            n = base**length+1
            mask = phase(base, length)
            assert transfer(base, length) == n-1-2*sum(mask)
            stats["transfers"] += 1
            if not is_prime(n):
                continue
            stats["prime rows"] += 1
            x = np.arange(1, n, dtype=np.int64)
            lookup = 1-2*np.frombuffer(mask, dtype=np.uint8).astype(np.int64)
            power = x.copy()
            for exponent in range(2, min(17, n)):
                power = power*x % n
                if exponent not in (2, 3, 4, 5, 8, 16):
                    continue
                for a in (1, 3):
                    signs = lookup[a*power % n]
                    scaled = lookup[a*power*pow(base, exponent, n) % n]
                    assert np.array_equal(scaled, signs)
                    stats["proportional"] += 1
                    if exponent == n-1:
                        assert signs.min() == signs.max()
                    words = signs.reshape((base,)*length)
                    for missing in (1, 2):
                        check_prediction(words, missing, stats)
                    if n <= 4100 and length <= 4:
                        for group in (2, 4):
                            if base % group == 0:
                                low_groups(words, group, stats)
                    if n <= 300:
                        for modulus in (3, 5, 8):
                            checksum_trees(words, modulus, stats)
            # At exponent p-1 even the entire unobserved input gives a constant.
            assert all(pow(y, n-1, n) == 1 for y in range(1, n))
            stats["constant exponent"] += 1
    print("Finite controls", stats)


if __name__ == "__main__":
    margins()
    panel()
