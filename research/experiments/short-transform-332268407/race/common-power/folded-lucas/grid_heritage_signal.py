"""Use small-field order readouts to rank unseen multipliers on the screened grid."""
from argparse import ArgumentParser
from math import gcd, prod, sqrt
from time import process_time

import numpy as np
from flint import ctx, fmpz
from gmpy2 import gcd as gmp_gcd, is_probab_prime, powmod

from grid_heritage_adaptive import D, FIRST, STOP, W
from grid_heritage_density import candidates
from grid_heritage_window import survivors


def orders(q, degree, t):
    """Return the exact order of -(Wt²)^degree at an active q. Zero means q|t."""
    j = (q-1)//(2*degree)
    assert q < 1 << 32 and 1 <= j <= 1024
    # Build the tiny subgroup of j-th roots by enumerating powers of one generator.
    for b in range(2, q):
        step = pow(b, 2*degree, q)
        table = {pow(step, k, q): j//gcd(j, k) for k in range(j)}
        if len(table) == j:
            break
    assert len(table) == j
    table[0] = 0
    residues = np.array(sorted(table), dtype=np.uint64)
    order = np.array([table[int(x)] for x in residues], dtype=np.uint16)
    x = (t*t % q)*(W % q) % q
    for _ in range(degree.bit_length()-1):
        x = x*x % q
    z = (q-x) % q
    indices = np.searchsorted(residues, z)
    assert np.array_equal(residues[indices], z)
    for i in range(0, len(t), 4096):
        r, v = int(order[indices[i]]), int(z[i])
        assert v == -pow(W*int(t[i])**2, degree, q) % q
        if v:
            assert pow(v, r, q) == 1
            assert all(pow(v, r//int(p), q) != 1 for p, _ in fmpz(r).factor())
    return order[indices]


def features(degree, cutoff, t):
    live = np.ones(len(t), dtype=bool)
    rows = []
    for q in candidates(degree, cutoff):
        j = (q-1)//(2*degree)
        if pow(W, (q-1)//2, q) != pow(-1, j, q):
            continue
        row = orders(q, degree, t)
        live &= row != 1
        rows.append(row)
    print("Active primes, labels before and after", len(rows), len(live), live.sum())
    return live, [row[live] for row in rows]


def reduced_prime(t, degree, primes):
    """Pocklington with the known part W^degree > sqrt(N)."""
    n = 1 + (W*t*t)**degree
    if not is_probab_prime(n):
        return False
    assert W > t*t and W**(2*degree) > n
    pending = set(primes)
    for a in range(2, 256):
        if powmod(a, n-1, n) != 1:
            return False
        pending = {p for p in pending if gmp_gcd(powmod(a, (n-1)//p, n)-1, n) != 1}
        if not pending:
            return True
    raise ArithmeticError("No proof or disproof")


def rank(rows, train, positive):
    """Empirical log odds with 256 observations of shrinkage to the training rate."""
    rate = positive[train].mean()
    learned = np.zeros((~train).sum())
    proximity = np.zeros_like(learned)
    for row in rows:
        size = int(row.max())+1
        matches = np.bincount(row[train & positive], minlength=size) + 256*rate
        misses = np.bincount(row[train & ~positive], minlength=size) + 256*(1-rate)
        test = row[~train]
        learned += np.log(matches/misses)[test]
        proximity -= np.divide(1., test, out=np.zeros_like(learned), where=test != 0)
    return {"near-miss": proximity, "learned": learned}


def evaluate(scores, positive):
    total = len(positive)
    rate = positive.mean()
    k = total * 1_878_397 // 6_450_191
    mean = k*rate
    sd = sqrt(k*rate*(1-rate)*(total-k)/(total-1))
    print("Held out, positives, chosen, reference, SD", total, positive.sum(), k, mean, sd)
    counts = []
    for name, score in scores.items():
        picks = np.argsort(-score, kind="stable")[:k]
        count = int(positive[picks].sum())
        counts.append(count)
        print(name, "positives, ratio, standardized difference", count, count/mean, (count-mean)/sd)
    return total, int(positive.sum()), k, *counts


def replay(degree, cutoff, size):
    start = process_time()
    ctx.threads = 1
    parts = [(int(p), e) for p, e in fmpz(W).factor()]
    assert all(fmpz(p).is_prime() for p, _ in parts)
    assert prod(p**e for p, e in parts) == W
    assert prod(p for p, e in parts if p != 2 and e == 1) > STOP
    whole = survivors()
    split = len(whole)//2
    rng = np.random.default_rng(2310)
    sample = []
    for start_i in (0, split):
        pool = split if degree == D else np.flatnonzero(whole[start_i:start_i+split])
        sample.append(start_i+rng.choice(pool, size, replace=False))
    indices = np.concatenate(sample)
    t = (FIRST+indices).astype(np.uint64)
    live, rows = features(degree, cutoff, t)
    train = indices[live] < split
    if degree == D:
        assert not (whole[indices] & ~live).any()
        positive = whole[indices[live]]
    else:
        primes = [p for p, _ in parts]
        positive = np.array([reduced_prime(int(x), degree, primes) for x in t[live]])
        for x, result in zip(t[live][::512], positive[::512]):
            assert bool(fmpz(1+(W*int(x)**2)**degree).is_prime()) == result
    print("Degree, training labels, positives", degree, train.sum(), positive[train].sum())
    counts = evaluate(rank(rows, train, positive), positive[~train])
    if degree == D:
        assert counts == (125_647, 100_861, 36_590, 29_418, 29_406)
    else:
        assert counts == (16_250, 927, 4_732, 281, 246)
    print("CPU seconds", process_time()-start)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--reduced", action="store_true")
    if parser.parse_args().reduced:
        replay(2, 1024, 1 << 15)
    else:
        replay(D, 1 << 32, 1 << 17)
