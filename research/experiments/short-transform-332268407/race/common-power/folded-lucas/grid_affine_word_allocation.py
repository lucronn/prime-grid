"""Weighted bit counts for dense prime-search batches with shared exponents."""
from contextlib import redirect_stdout
from io import StringIO
from itertools import combinations
from time import process_time

import numpy as np
from flint import arb, ctx
from gmpy2 import invert, mpq, mpz

import grid_affine_word_shifts as grid
from grid_affine_word_bands import screened_bands
from grid_strip_holdout import small_primes


D = grid.SIZE
M = grid.COUNT//2
LOSS = 16*M*(M-1)
N = 332_204_006
HALF = 4_728_740
BITS_PER_YEAR = int(8*grid.RATE*grid.YEAR)
SCALE = 4096
WINDOW = 1024
PRECISION = 4*WINDOW+32
SHARED_LIMIT = WINDOW+PRECISION+8


def exponent_budget(rows):
    """One capacity per shared prime and one per level of the power of two."""
    groups = {}
    for i, b in enumerate(rows):
        h = (b & -b).bit_length()-1
        for k in range(1, h+1):
            groups.setdefault(-k, []).append(i)
        u = b >> h
        for p in small_primes(u):
            if u % p == 0:
                groups.setdefault(p, []).append(i)
                u //= p
        assert u == 1
    capacity = {p: SCALE if p < 0 else (p**SCALE).bit_length()-1 for p in groups}
    return groups, capacity


def allocate(rows, capacities, minimum, price):
    groups, supply = exponent_budget(rows)
    weights = [0]*len(rows)
    # Spend the least flexible budgets first. No optimality assumption is needed.
    for p in sorted(groups, key=lambda p: (len(groups[p]), p)):
        available = supply[p]
        for i in sorted(groups[p], key=lambda i: -capacities[i]*minimum[i]):
            amount = available
            if price:
                cap = (price+minimum[i]-1)//minimum[i]
                amount = min(amount, cap-weights[i])
            assert 0 <= amount <= available
            weights[i] += amount
            available -= amount
    assert sum(weights) <= sum(supply.values())
    return weights


def widths(rows, flags, selection):
    """Bound all subsets of at least selection labels. All bit totals are integers."""
    capacities = list(map(int, flags.sum(axis=1)))
    assert sum(capacities) == 7_572_086
    minimum = [grid.floor_bits(b)+32 for b in rows]
    assert min(minimum) == N
    full = sum(capacities) == selection
    price = 0 if full else 8*SCALE*N
    weights = allocate(rows, capacities, minimum, price)
    weighted = price*selection - sum(weights)*LOSS
    plain_price = 0 if full else 339_000_000
    plain = plain_price*selection-len(rows)*LOSS
    for minimum_i, weight, active in zip(minimum, weights, flags, strict=True):
        cols = np.flatnonzero(active)+1
        assert not (cols % 2).any()
        bits = minimum_i+16*(cols-2)
        assert int(bits[-1])*weight < 1 << 63
        if full:
            plain += int(bits.sum())
            weighted += weight*int(bits.sum())
        else:
            assert len(cols)*price < 1 << 63
            plain -= int(np.maximum(plain_price-bits, 0).sum())
            weighted -= int(np.maximum(price-weight*bits, 0).sum())
    assert D % SCALE == 0
    operations = N-24-WINDOW-SHARED_LIMIT-1
    print("Selected, allocation ticks, weighted, plain", selection, sum(weights), weighted, plain)
    print("Dense write years, multiplicative and signed doubling",
          (D//SCALE)*weighted/BITS_PER_YEAR, operations*plain/BITS_PER_YEAR)


def separate(rows):
    """Verify open Farey intervals containing the normalized ratios and their margins."""
    ctx.prec = PRECISION+128
    denominator_limit = 1 << (2*WINDOW+2)
    scale = mpz(1) << PRECISION
    log_two = arb(2).log()
    points = []
    for b in rows:
        exponent = D*arb(b).log()/log_two
        theta = arb(2)**(exponent-exponent.floor())
        assert 1 < theta < 2
        points.append(theta)
    count = 0
    for left, right in combinations(points, 2):
        value = (left/right)*(arb(2)**PRECISION)
        center = int(value.floor().unique_fmpz())
        assert center < value < center+1
        near = mpq(center, scale).limit_denominator(denominator_limit)
        a, b = near.numerator, near.denominator
        assert 1 < b <= denominator_limit
        sign = 1 if a*scale < center*b else -1
        d = denominator_limit-(denominator_limit+sign*invert(a, b)) % b
        c = (a*d+sign)//b
        assert 1 <= d <= denominator_limit and b+d > denominator_limit
        assert c*b-a*d == sign
        assert sign*(center*b-a*scale) > 2*b
        assert sign*(c*scale-center*d) > 2*d
        count += 1
    print("Separated row pairs, correction bits, ratio bits, boundary bits",
          count, WINDOW, PRECISION, SHARED_LIMIT)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for this replay")
    ctx.prec = 192
    ctx.threads = 1
    with redirect_stdout(StringIO()):
        rows, flags = screened_bands()
    started = process_time()
    widths(rows, flags, HALF)
    widths(rows, flags, int(flags.sum()))
    separate(rows)
    print("Certificate CPU seconds after screening", round(process_time()-started, 4))
