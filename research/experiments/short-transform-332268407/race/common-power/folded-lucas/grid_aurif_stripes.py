"""Certify the leading diagonal and bound every unseen single-prime strip."""

from hashlib import sha256
from math import prod
from time import process_time

import numpy as np
from flint import ctx, fmpz
from gmpy2 import gcd, mpz

from grid_aurif_tower import ROWS, WIDTH, first_columns, initial_mask, label, strike
from grid_straight_check import LAST, prime

Q = 25_918_751
CAP = 170


def diagonal():
    assert prime(Q)
    two = pow(2, 625, Q)
    assert pow(40, 625, Q) == 1
    assert pow(two, 65, Q) == 1 and pow(two, 5, Q) != 1 and pow(two, 13, Q) != 1
    starts = np.fromiter(first_columns(), dtype=np.int32)
    base = initial_mask(starts)
    a = starts[:, None] + np.arange(WIDTH, dtype=np.int32)
    b = np.arange(ROWS.start, ROWS.stop, dtype=np.int32)[:, None]
    stripe = (a - 3*b) % 65
    for bit, sign, classes in ((1, 1, [21, 47]), (2, -1, [8, 60])):
        hits = [r for r in range(65) if label(sign*pow(5, 312, Q)*pow(two, r, Q)) % Q == 0]
        assert hits == classes
        selected = (stripe == hits[0]) | (stripe == hits[1])
        eligible = np.count_nonzero(selected & ((base & bit) != 0))
        print("Sign, residues, raw and eligible", sign, hits, selected.sum(), eligible)
        assert (int(selected.sum()), int(eligible)) == (
            (256705, 201266) if sign == 1 else (256708, 201270))


def small_periods():
    """Enumerate all possible prime divisors with joint period at most CAP."""
    step = mpz(5)**3125
    fives = mpz(1)
    periods = {}
    seen = set()
    largest = 0
    for h in range(1, CAP+1):
        fives *= step
        common = gcd((mpz(1) << (6250*h))-1, fives-1)
        largest = max(largest, common.bit_length())
        factors = [(int(q), e) for q, e in fmpz(int(common)).factor()]
        assert prod(q**e for q, e in factors) == common
        for q, _ in factors:
            assert q <= LAST and prime(q)
            seen.add(q)
            if q % 6250 == 1:
                periods.setdefault(q, h)
    assert periods[Q] == 13
    assert (len(seen), max(seen), largest, len(periods)) == (305, 66675001, 496, 57)
    print("Primes, largest, max gcd bits, possible primes", len(seen), max(seen),
          largest, len(periods))


def large_periods():
    """For each horizontal period p, use the smallest possible odd row stride."""
    def bound(p):
        stride = CAP//p + 1
        if stride % 2 == 0:
            stride += 1
        row_count = (len(ROWS) + stride-1)//stride
        return row_count*((WIDTH+p-1)//p), p, stride

    # For p >= WIDTH there is at most one column per row.
    best = max(bound(p) for p in range(1, WIDTH+1))
    assert best == (49_152, 1, 171)
    print("Upper bound, horizontal period, row stride", best)


def best_five():
    """On the million-screened input measure all overlaps between the leaders."""
    starts = np.fromiter(first_columns(), dtype=np.int64)
    mask = initial_mask(starts)
    for q in range(6251, 1_000_001, 6250):
        if prime(q):
            strike(mask, starts, q)
    assert sha256(mask).hexdigest() == "d927499b08a1789f6edd93502dee77804ae0d7f5d2a14b17def57f704c8d0f08"
    primes = [Q, 2_800_001, 2_350_001, 2_950_001, 6_100_001]
    patterns = np.zeros((2, *mask.shape), np.uint8)
    for i, q in enumerate(primes):
        assert prime(q)
        rest = mask.copy()
        assert strike(rest, starts, q)
        hits = mask ^ rest
        for j in (0, 1):
            patterns[j] |= ((hits >> j) & 1) << i
    counts = np.bincount(patterns.ravel(), minlength=32)
    sizes = [int(counts[(np.arange(32) & subset) != 0].sum()) for subset in range(32)]
    print("Individual cuts", [sizes[1 << j] for j in range(5)])
    previous = 0
    for k in range(1, 6):
        ranked = sorted(((sizes[s], s) for s in range(32) if s.bit_count() == k), reverse=True)
        total, chosen = ranked[0]
        assert chosen == (1 << k)-1 and total-previous > 52_555
        assert len(ranked) == 1 or ranked[1][0] < total
        print("Best", k, "total, marginal, runner-up among leaders", total, total-previous,
              ranked[1][0] if len(ranked) > 1 else None)
        previous = total
    assert previous == 628_607


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    diagonal()
    small_periods()
    large_periods()
    best_five()
    print("CPU seconds", process_time()-start)
