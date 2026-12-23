"""Deleting shifts in a complete Jacobi sum to encode local nonsquare signs."""

from collections import Counter
from itertools import combinations, product
from math import gcd, prod

from character import jacobi
from overlap_check import factor
from structure import primes_through
from word_sigma import C, SMALL
from zero_quadratics import matches, roots


def exclusions(shifts):
    values = []
    for k in range(len(shifts)+1):
        for subset in combinations(shifts, k):
            value = prod(subset)
            values.append(value)
            if k % 2:
                values.append(4*value)
    assert len(values) == len(set(values))
    return values


def direct(n, values):
    return sum(jacobi(x, n) for x in range(n)
               if all(gcd(x-u, n) == 1 for u in values)) % 3


def local(p, e, values):
    deleted = {u % p for u in values if u % p}
    if e % 2:
        total = -sum(jacobi(u, p) for u in deleted)
    else:
        total = p-1-len(deleted)
    return total*pow(p, e-1, 3) % 3


def separate(shift):
    return (1, shift, 4*shift)


def reduced(shifts):
    return [separate(-1), *((1, -a) for a in shifts[1:])]


def check_grid():
    stats = Counter()
    primes = primes_through(32)
    for k in (0, 1, 2):
        for n in range(7, 1024, 8):
            if gcd(n, prod(SMALL[:k])) != 1:
                continue
            shifts = roots(n, k)
            values = exclusions(shifts)
            parts = factor(n, primes)
            total = direct(n, values)
            assert total == prod(local(p, e, values) for p, e in parts) % 3
            short = prod(direct(n, separate(a)) for a in shifts) % 3
            assert short == prod(local(p, e, separate(a))
                                 for p, e in parts for a in shifts) % 3
            compact = prod(direct(n, row) for row in reduced(shifts)) % 3
            assert compact == prod(local(p, e, row)
                                   for p, e in parts for row in reduced(shifts)) % 3
            collision = any(len({u % p for u in values}) < len(values) for p, e in parts)
            expected = all(matches(p, shifts) for p, e in parts)
            clean = not collision and all(e == 1 for p, e in parts)
            if clean:
                assert bool(total) == bool(short) == bool(compact) == expected
            stats["inputs"] += 1
            stats["clean"] += clean
            stats["collisions"] += collision
            stats["single disagreement"] += bool(total) != expected
            stats["separate disagreement"] += bool(short) != expected
            stats["reduced disagreement"] += bool(compact) != expected
            stats["prime lost single"] += parts == [(n, 1)] and not total
            stats["prime lost separate"] += parts == [(n, 1)] and not short
    print("trit grid", dict(stats))


def classes():
    shifts = roots(C, 6)
    values = exclusions(shifts)
    assert max(values)-min(values) < 2**25
    assert max(map(abs, values)) < 2**25
    for signs in product((-1, 1), repeat=len(shifts)):
        terms = sum((1+k % 2)*prod(row) for k in range(len(signs)+1)
                    for row in combinations(signs, k))
        assert (-terms) % 3 == (2 if all(x == -1 for x in signs) else 0)
        assert prod(x-1 for x in signs) % 3 == (1 if all(x == -1 for x in signs) else 0)
        compact = (signs[0]-1)*prod(-1-signs[0]*x for x in signs[1:])
        assert bool(compact % 3) == all(x == -1 for x in signs)
    print("classes, shifts, bounds", 2**len(shifts), len(values), min(values), max(values))
    primes = primes_through(100_000)
    good = []
    bad = []
    for p in primes:
        if p < 1000 or len({u % p for u in values}) < len(values):
            continue
        if matches(p, shifts):
            good.append(p)
        elif p % 3 == 2:
            bad.append(p)
        if len(good) >= 3 and len(bad) >= 3:
            break
    assert len(good) >= 3 and len(bad) >= 3
    for p in (good[0], bad[0]):
        # For primes a nonunit difference is just a residue equality.
        removed = {u % p for u in values}
        actual = sum(jacobi(x, p) for x in range(p) if x not in removed) % 3
        assert actual == local(p, 1, values)
        print("representative prime, trit", p, actual)
    stats = Counter()
    for exps in product(range(4), repeat=4):
        parts = [(p, e) for p, e in zip(good[:2]+bad[:2], exps) if e]
        if not parts:
            continue
        full = prod(local(p, e, values) for p, e in parts) % 3
        separate_value = prod(local(p, e, separate(a)) for p, e in parts for a in shifts) % 3
        compact = prod(local(p, e, row) for p, e in parts for row in reduced(shifts)) % 3
        assert bool(full) == bool(separate_value) == bool(compact)
        assert bool(full) == all((p in good) == bool(e % 2) for p, e in parts)
        stats["CRT cases"] += 1
        stats["nonzero"] += bool(full)
        stats["extra from squares"] += bool(full) and any(p in bad for p, e in parts)
    print("mixtures", dict(stats))
    # Two bad factors with equal signatures preserve the good prime's global signs.
    seen = {}
    for p in bad:
        signature = tuple(jacobi(a, p) for a in shifts)
        if signature in seen:
            triple = good[0], seen[signature], p
            n = prod(triple)
            assert n % 8 == 7 and roots(n, 6) == shifts
            naive = -sum(jacobi(u, n) for u in values) % 3
            actual = prod(local(q, 1, values) for q in triple) % 3
            assert naive == 2 and actual == 0
            print("global deletion counterexample, naive, actual", triple, naive, actual)
            break
        seen[signature] = p
    else:
        raise AssertionError("No matched bad factors")


if __name__ == "__main__":
    check_grid()
    classes()
