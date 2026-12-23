"""Invert the switching time between two sphere-tree words one trit at a time."""
from collections import Counter
from itertools import product
from time import process_time

import numpy as np
from flint import ctx, fmpz_mod_ctx, fmpz_mod_mat

from grid_record_ternary import E, M
from grid_sphere_tree import tree

PREFIX = 12
PRECISION = 19
LONG = 40


def moves(q):
    return {s: np.array([[0, 0, 2], [s, -1, 0], [s, 3, 0]], np.int64)
            *pow(2, -1, q) % q for s in (-1, 1)}


def block(word, q):
    steps = moves(q)
    a = np.eye(3, dtype=np.int64)
    for s in word:
        a = steps[s] @ a % q
    return a


def blocks():
    candidates = {}
    for w in product((-1, 1), repeat=8):
        a = block(w, 9)
        if np.array_equal(a % 3, np.eye(3)):
            assert a[2, 1] == 0 and a[2, 2] == 1
            candidates[w] = int(a[2, 0]//3)
    assert sorted(Counter(candidates.values()).values()) == [1, 4, 4]
    return candidates


def power(a, i, q):
    answer = np.eye(3, dtype=np.int64)
    while i:
        if i % 2:
            answer = answer @ a % q
        a = a @ a % q
        i //= 2
    return answer


def solve(prefix_length, n, earlier, later, coefficients):
    """Invert the unique switch class for the physical target N = 1 mod 3^h."""
    q = 3**PRECISION
    assert 3*q*q < 2**63
    depth = prefix_length + 8*n
    target = (8-pow(4, -depth, q)) % q
    a, b = block(later, q), block(earlier, q)
    # Each block has determinant one, so the adjugate gives its inverse.
    inverse = np.column_stack([np.cross(b[(i+1) % 3], b[(i+2) % 3]) for i in range(3)]) % q
    assert np.array_equal(b @ inverse % q, np.eye(3))
    start = np.array([(2*u, y, z) for u, y, z in tree(prefix_length)], np.int64)
    start = start*pow(2, -prefix_length, q) % q
    slope = 2*(coefficients[later]-coefficients[earlier])*(start[:, 0] % 3)*(start[:, 2] % 3) % 3
    assert np.all(slope != 0)
    left = np.zeros_like(start)
    left[:, 2] = 1
    right = start @ power(b, n, q).T % q
    switch = np.zeros(len(left), np.int64)
    totals = []
    period = 1
    for _ in range(1, PRECISION):
        z = (left*right).sum(axis=1) % q
        difference = target-z*z
        assert np.all(difference % (3*period) == 0)
        digit = (difference//(3*period) % 3)*slope % 3
        for value in (1, 2):
            idx = np.flatnonzero(digit == value)
            left[idx] = left[idx] @ power(a, value, q) % q
            right[idx] = right[idx] @ power(inverse, value, q).T % q
        switch += digit*period
        period *= 3
        # Count representatives in 1..n-1, excluding constant words.
        totals.append(int(np.sum((n-1-switch)//period + (switch > 0))))
        a = power(a, 3, q)
        inverse = power(inverse, 3, q)
    z = (left*right).sum(axis=1) % q
    assert np.all((target-z*z) % q == 0)
    assert period > n
    keep = np.flatnonzero((switch > 0) & (switch < n))
    assert len(keep) == totals[-1]
    return totals, [(int(j), int(switch[j])) for j in keep]


def exact_block(word, ring):
    """Integer steps before normalization for independent verification."""
    a = fmpz_mod_mat([[1, 0, 0], [0, 1, 0], [0, 0, 1]], ring)
    for s in word:
        a = fmpz_mod_mat([[0, 0, 2], [s, -1, 0], [s, 3, 0]], ring)*a
    return a


def verify_small(coefficients):
    depth, n = 3, 9
    e = 2*(depth+8*n)+3
    checked = 0
    for b, a in product(coefficients, repeat=2):
        if coefficients[a] == coefficients[b]:
            continue
        totals, _ = solve(depth, n, b, a, coefficients)
        literal = [0]*len(totals)
        for point in tree(depth):
            for i in range(1, n):
                u, y, z = point
                for sign in b*(n-i)+a*i:
                    u, y, z = z, 2*sign*u-y, 2*sign*u+3*y
                N = (1 << e)-z*z
                for j in range(len(totals)):
                    literal[j] += N % (3**(j+2)) == 1
                checked += 1
        assert totals == literal
    assert checked == 3072
    print("Direct controls", checked)


def verify_period():
    """Four positive steps repeated. Both observed residues have full period."""
    word = (1,)*4
    assert block(word, 9).tolist() == [[1, 0, 3], [3, 1, 6], [6, 0, 1]]
    for h in range(2, 11):
        q = 3**h
        g = block(word, q)
        start = np.array([2, 1, 1], np.int64)
        v, scale = start, 1
        normalized, physical = set(), set()
        for _ in range(q//3):
            z2 = int(v[2])**2 % q
            normalized.add(z2)
            physical.add(scale*(8-z2) % q)
            v = g @ v % q
            scale = 256*scale % q
        assert np.array_equal(v, start) and scale == 1
        assert normalized == physical == set(range(1, q, 3))
    print("Verified full period through", q//3)


def check_best(best, n):
    h, j, i, b, a, z = best
    assert (h, j, i, n-i) == (28, 648, 19151329, 1610723)
    assert b == (-1, 1, 1, -1)*2 and a == (1, -1, -1, 1)*2
    assert z == 247862858439186679
    prefix = tuple(1 if c == "1" else -1 for c in format(j, f"0{PREFIX}b"))
    ring = fmpz_mod_ctx(49)
    v = exact_block(prefix, ring)*fmpz_mod_mat([[2], [1], [1]], ring)
    result = exact_block(a, ring)**i * (exact_block(b, ring)**(n-i) * v)
    residue = int(result[2, 0])
    assert residue == 29 and (pow(2, E, 49)-residue**2) % 49 == 21
    print("Best path gives z mod 49 = 29 and N mod 49 = 21")


def main():
    ctx.threads = 1
    started = process_time()
    coef = blocks()
    verify_small(coef)
    verify_period()
    assert (M-PREFIX) % 8 == 0
    n = (M-PREFIX)//8
    totals = np.zeros(LONG+1, np.int64)
    ring = fmpz_mod_ctx(3**LONG)
    seeds = [fmpz_mod_mat([[2*u], [y], [z]], ring) for u, y, z in tree(PREFIX)]
    matrices = {w: exact_block(w, ring) for w in coef}
    target = pow(2, E, 3**LONG)-1
    records = []
    for b, a in product(coef, repeat=2):
        if coef[a] == coef[b]:
            continue
        counts, hits = solve(PREFIX, n, b, a, coef)
        totals[1] += (n-1)*len(seeds)
        totals[2:PRECISION+1] += counts
        for j, i in hits:
            z = int(((matrices[a]**i)*(matrices[b]**(n-i))*seeds[j])[2, 0])
            diff = target-z*z
            assert diff % (3**PRECISION) == 0
            h = PRECISION
            while h < LONG and diff % (3**(h+1)) == 0:
                h += 1
                totals[h] += 1
            records.append((h, j, i, b, a, z))
    assert len(records) == totals[PRECISION] and not totals[LONG]
    best = max(records)
    assert (totals[1], len(records), totals[28], totals[29]) == (4081985323008, 10639, 1, 0)
    check_best(best, n)
    print("Depth, switch length, sign paths", M, n, int(totals[1]))
    print("Counts starting at h=1", totals[1:best[0]+2].tolist())
    print("Best h, prefix, switch, words, z", best)
    print("CPU seconds", round(process_time()-started, 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
