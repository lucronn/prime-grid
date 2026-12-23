"""Run the norm screens before recovering the denominator, including rotated starts."""

from collections import Counter
from math import gcd

from binary_rank import timed
from character import jacobi
from cubic_lift import pool
from root_adaptive import candidates, compressed, weight_at
from root_adaptive_norm import local_test
from root_mixed import DigitSolver, arguments
from root_planted import infer, residual
from root_real import literal
from signed_root import run_controls
from structure import primes_through


def denominator_target(solver, t, poly):
    target = [0]*solver.m
    for j, x in enumerate(poly):
        wrap, i = divmod(2*t+j, solver.m)
        value, rem = divmod(x << (2*solver.shifts[t]), solver.c**wrap)
        assert not rem
        target[i] = value
    return target


def filtered(solver, primes, t, a, b, counts):
    n, k, m, d = solver.n, solver.k, solver.m, solver.d
    counts["trials"] += 1
    poly, _ = compressed(n, k, m, t, 1, a, b, d)
    if not sum(poly):
        counts["zero numerator"] += 1
        return False
    if not local_test(poly, k, n, m, abs(d), counts):
        counts["probe failures"] += 1
        return False
    for p in primes:
        if p != abs(d) and k % p and not local_test(poly, k, n, m, p, counts):
            counts["other failures"] += 1
            return False
    counts["second calls"] += 1
    target = denominator_target(solver, t, poly)
    bottom = solver.recover(target)
    if bottom is None or solver.exact_square(bottom) != target:
        return False
    den = sum(x << j for x, j in zip(bottom, solver.shifts))
    top = (a << solver.shifts[t])+(b << solver.shifts[(t+1) % m])
    assert (top*top-d*den*den) % (solver.c-1) == 0
    return gcd(den, solver.c-1) == 1


def serve(n, k, d, primes, counts):
    solver = DigitSolver(n, k, d, 4, abs(d)//2, counts)
    for t in range(4):
        weight = weight_at(n, k, 4, t, 1)
        for a, b in candidates(weight, abs(d), min(8, abs(d)//2), "all"):
            if filtered(solver, primes, t, a, b, counts):
                return True
    return False


def rotations():
    counts = Counter()
    for n, k in ((13, 1), (19, 4), (23, 7)):
        for m in (4, 8, 16):
            p = next(arguments((k << n)-1, [q for q in primes_through(509) if q > 30], counts))
            solver = DigitSolver(n, k, p, m, p//2, counts)
            for h in range(1, m//2):
                profiles = set()
                for t in range(m):
                    weight = weight_at(n, k, m, t, h)
                    profile = tuple((2*t+j)//m for j in range(1, 2*h+1))
                    profiles.add((weight, profile))
                    for a, b in candidates(weight, p, p//2, "first"):
                        poly, sparse = compressed(n, k, m, t, h, a, b, p)
                        word = tuple(sparse.get(j, 0) for j in range(m))
                        digits = [0]*m
                        digits[t], digits[(t+h) % m] = a, b
                        square = solver.exact_square(digits)
                        assert infer(solver, square) == word
                        assert residual(solver, square, word) == denominator_target(solver, t, poly)
                        counts["rotations"] += 1
                        counts["wrapped numerator"] += t+h >= m
                        counts["mixed wraps"] += profile[0] != profile[-1]
                assert len(profiles) <= 4*h+4
                counts["profiles"] += len(profiles)
    print("rotation controls", dict(counts))


def audit():
    times, counts = Counter(), Counter()
    with timed(times, "setup"):
        cases = pool()
        bank = [p for p in primes_through(509) if p >= 17]
        small = [p for p in primes_through(97) if p % 4 == 1]
    for value, (n, k) in cases.items():
        source = arguments(value, bank, counts)
        for _ in range(5):
            p = next(source)
            assert not serve(n, k, p*jacobi(p, value), small, counts)
    assert counts["trials"] == 1453
    print("full norm-filter audit", dict(counts))
    positive = Counter()
    for d, a, b in ((-12941, 39, 303), (2238749, 29, 17490)):
        solver = DigitSolver(31, 1, d, 4, abs(d)//2, positive)
        assert filtered(solver, small, 0, a, b, positive)
    print("positive controls", dict(positive))
    for fallback in (False, True):
        def keep(value, counts):
            n, k = cases[value]
            source = arguments(value, bank, counts)
            for _ in range(5):
                p = next(source)
                counts["requests"] += 1
                if not serve(n, k, p*jacobi(p, value), small, counts):
                    if not fallback or not literal(value, p, counts):
                        return False
            return True
        run_controls(cases, "filtered fallback" if fallback else "filtered", keep, times["setup"])


if __name__ == "__main__":
    rotations()
    audit()
