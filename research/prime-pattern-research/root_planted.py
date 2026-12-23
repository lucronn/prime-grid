"""Prescribe a sparse numerator, infer centered carries, and audit the exact residual."""

from collections import Counter
from itertools import combinations
from math import gcd

from binary_rank import timed
from character import jacobi
from cubic_lift import centered, pool
from root_mixed import DigitSolver, arguments
from root_real import literal
from signed_root import run_controls
from structure import primes_through


def plants(m):
    # Negating every numerator digit has no effect on its square.
    for i in range(m):
        yield tuple(int(t == i) for t in range(m))
    for i, j in combinations(range(m), 2):
        for sign in (1, -1):
            yield tuple(int(t == i)+sign*int(t == j) for t in range(m))


def infer(solver, top_square):
    p = solver.ell
    partial = sum(top_square)*pow(solver.c-1, -1, p) % p
    result = []
    for x, scale in zip(top_square, solver.scales):
        result.append(centered(partial*scale, p))
        partial = (partial+x) % p
    assert (partial-solver.c*result[0]) % p == 0
    return tuple(result)


def residual(solver, square, word):
    positions = [h << s for h, s in zip((*word, solver.k*word[0]), solver.shifts)]
    output = []
    for x, lower, upper in zip(square, positions, positions[1:]):
        v, rem = divmod(x+lower-upper, solver.d)
        assert rem == 0
        output.append(v)
    return output


def planted(solver, top, counts, audit):
    counts["plants"] += 1
    square = solver.exact_square(top)
    word = infer(solver, square)
    target = residual(solver, square, word)
    bottom = solver.recover(target)
    found = False
    if bottom is not None:
        counts["second roots"] += 1
        if solver.exact_square(bottom) == target:
            counts["exact"] += 1
            a, b = (sum(x << s for x, s in zip(vec, solver.shifts)) for vec in (top, bottom))
            found = gcd(b, solver.c-1) == 1
            assert (a*a-solver.d*b*b) % (solver.c-1) == 0
            counts["unit"] += found
    if audit:
        ref = solver.solve(word)
        assert bool(ref) == found
        if found:
            assert ref[0] in (top, tuple(-x for x in top))
            assert ref[1] in (bottom, tuple(-x for x in bottom))
            assert solver.n == 7
            if solver.k == 1:
                assert solver.d == -29 and 7**2+29*8**2 == 15*127
                assert (8**2+29*9**2) == 19*127
                assert 15**2+29 == 2*127 and (a*a+29*b*b)//127 in (8, 15, 19)
            else:
                assert solver.m == 4 and solver.d*8**2 == solver.c-1+(32+top[-1])**2
            print("hit n, k, d, top, bottom, word", solver.n, solver.k, solver.d,
                  top, bottom, word)
    return found


def serve(n, k, d, counts, audit=False):
    found = False
    for m in (2, 4):
        solver = DigitSolver(n, k, d, m, abs(d)//2, counts)
        for top in plants(m):
            if planted(solver, top, counts, audit):
                found = True
                if not audit:
                    return True
    return found


def failures():
    # At both positions u = 1/sqrt(2). The residual is a + b u.
    for n, d, word, a2, b in ((7, -5, (1, 6), 9, 1), (13, 13, (2, -4), 20, -10)):
        solver = DigitSolver(n, 1, d, 2, abs(d)//2, Counter())
        top = solver.exact_square((1, 0))
        assert infer(solver, top) == tuple(centered(h, abs(d)) for h in word)
        target = residual(solver, top, word)
        assert target == [a2, b << (1+n//2)]
        assert a2 > 0 and a2*a2 > 2*b*b
        bottom = solver.recover(target)
        if n == 7:
            assert bottom in ((2, -1), (-2, 1))
            assert solver.exact_square(bottom) != target and gcd(-6, 127) == 1
            assert (1+5*36) % 127 and jacobi(2, 11) == jacobi(79, 11) == -1
        else:
            assert bottom is None and jacobi(50, 13) == -1
        assert solver.solve(word) is None
    print("separate finite and exact failures", 2)


def audit():
    setup = Counter()
    with timed(setup, "pool"):
        cases = pool()
    with timed(setup, "trial"):
        trial = primes_through(997)
    with timed(setup, "bank"):
        primes = [p for p in primes_through(509) if p >= 17]
    counts = Counter()
    for value, (n, k) in cases.items():
        source = arguments(value, primes, counts)
        for _ in range(5):
            p = next(source)
            counts["served"] += serve(n, k, p*jacobi(p, value), counts, audit=True)
    print("full planted and two-root comparison", dict(counts))

    run_controls(cases, "uniform", lambda v, c: True, setup["pool"])
    run_controls(cases, "TF997", lambda v, c: all(v == p or v % p for p in trial),
                 setup["pool"]+setup["trial"])
    for mode in ("literal", "planted", "fallback"):
        def keep(value, counts):
            n, k = cases[value]
            source = arguments(value, primes, counts)
            for _ in range(5):
                p = next(source)
                counts["reached"] += 1
                if mode != "literal" and serve(n, k, p*jacobi(p, value), counts):
                    continue
                if mode == "planted" or not literal(value, p, counts):
                    return False
            return True
        run_controls(cases, mode, keep, setup["bank"]+setup["pool"])


if __name__ == "__main__":
    failures()
    audit()
