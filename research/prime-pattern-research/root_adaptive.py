"""Adaptive radix numerators, compressed denominator squares, and full toy controls."""

from collections import Counter
from math import gcd

from binary_rank import timed
from character import jacobi
from cubic_lift import centered, pool
from root_mixed import DigitSolver, arguments
from root_planted import infer, residual
from root_real import literal
from signed_root import run_controls
from structure import primes_through


def length_squared(v):
    return v[0]**2+v[1]**2


def reduce_pairs(weight, p):
    """Gauss-reduce a+b*weight = 0 (mod p), with a deterministic sign convention."""
    u, v = (p, 0), (-weight % p, 1)
    while True:
        if length_squared(u) > length_squared(v):
            u, v = v, u
        dot = u[0]*v[0]+u[1]*v[1]
        size = length_squared(u)
        if 2*abs(dot) <= size:
            break
        q = (dot+size//2)//size
        v = (v[0]-q*u[0], v[1]-q*u[1])
    if u[0] < 0:
        u = (-u[0], -u[1])
    assert abs(u[0]*v[1]-u[1]*v[0]) == p and gcd(*u) == 1
    assert (u[0]+weight*u[1]) % p == 0
    return u, v


def weight_at(n, k, m, t, h):
    return k**((t+h)//m) << ((t+h)*n//m-t*n//m)


def compressed(n, k, m, t, h, a, b, d):
    """Return 2k*(denominator/u_t)^2 as a short polynomial, plus the carry digits."""
    assert 0 < h < m//2
    p = abs(d)
    second = b*weight_at(n, k, m, t, h)
    assert (a+second) % p == 0
    square = [0]*(2*h+1)
    square[0], square[h], square[-1] = 2*k*a*a, 4*k*a*second, 2*k*second**2
    y = [0]
    carries = {}
    for j in range(1, 2*h+1):
        wrap, index = divmod(2*t+j, m)
        scale = k**wrap << ((2*t+j)*n//m-2*(t*n//m))
        plateau = square[0] if j <= h else -square[0]
        digit = centered(plateau*pow(scale, -1, p), p)
        carries[index] = digit
        y.append(digit*scale)
    y.append(0)
    coefficients = []
    for j, value in enumerate(square):
        x, rem = divmod(value+y[j]-y[j+1], d)
        assert not rem
        coefficients.append(x)
    assert sum(coefficients)*d == 2*k*(a+second)**2
    return coefficients, carries


def candidates(weight, p, bound, mode):
    u, _ = reduce_pairs(weight, p)
    for j in range(1, bound//max(map(abs, u))+1):
        yield u[0]*j, u[1]*j
        if mode == "first":
            return
    if mode == "all":
        for b in range(-bound, bound+1):
            a = centered(-weight*b, p)
            if 0 < a <= bound and a*u[1] != b*u[0]:
                yield a, b


def check_pair(solver, t, a, b, audit):
    n, k, m, d = solver.n, solver.k, solver.m, solver.d
    q, sparse = compressed(n, k, m, t, 1, a, b, d)
    word = tuple(sparse.get(j, 0) for j in range(m))
    top = [0]*m
    top[t], top[(t+1) % m] = a, b
    if audit:
        square = solver.exact_square(top)
        assert infer(solver, square) == word
        target = residual(solver, square, word)
        expected = [0]*m
        for j, value in enumerate(q):
            wrap, index = divmod(2*t+j, m)
            x, rem = divmod(value << (2*(t*n//m)), (k << n)**wrap)
            assert rem == 0
            expected[index] = x
        assert expected == target
    result = solver.solve(word)
    if result:
        assert result[0] in (tuple(top), tuple(-x for x in top))
    return result


def search(n, k, d, counts, mode, audit=False):
    p = abs(d)
    solver = DigitSolver(n, k, d, 4, p//2, counts)
    bound = min(8, p//2)
    served = set()
    for t in range(4):
        w = weight_at(n, k, 4, t, 1)
        rows = list(candidates(w, p, bound, mode))
        if audit:
            expected = {(a, b) for a in range(1, bound+1) for b in range(-bound, bound+1)
                        if (a+b*w) % p == 0}
            assert len(rows) == len(expected) and set(rows) == expected
            u, _ = reduce_pairs(w, p)
            assert length_squared(u) <= min(map(length_squared, rows), default=p*p)
        for a, b in rows:
            counts["attempts"] += 1
            result = check_pair(solver, t, a, b, audit)
            if not result:
                continue
            if not audit:
                return True
            common = gcd(a, b)
            if common > 1:
                counts["nonprimitive"] += 1
                if not check_pair(solver, t, a//common, b//common, False):
                    counts["needs multiplier"] += 1
                    if counts["needs multiplier"] == 1:
                        print("first multiplier witness", n, k, d, t, a, b, result[1])
            served.add("all")
            if (a//common, b//common) == u:
                served.add("multiples")
                if common == 1:
                    served.add("first")
    if audit:
        counts.update("served "+key for key in served)
    return bool(served)


def controls():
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
            counts["requests"] += 1
            search(n, k, p*jacobi(p, value), counts, "all", audit=True)
    print("adaptive paired audit", dict(counts))
    run_controls(cases, "uniform", lambda v, c: True, setup["pool"])
    run_controls(cases, "TF997", lambda v, c: all(v == p or v % p for p in trial),
                 setup["pool"]+setup["trial"])
    for mode in ("literal", "first", "multiples", "all", "fallback"):
        def keep(value, counts):
            n, k = cases[value]
            source = arguments(value, primes, counts)
            for _ in range(5):
                p = next(source)
                counts["reached"] += 1
                selected = "all" if mode == "fallback" else mode
                if mode != "literal" and search(n, k, p*jacobi(p, value), counts, selected):
                    continue
                if mode not in ("fallback", "literal") or not literal(value, p, counts):
                    return False
            return True
        run_controls(cases, mode, keep, setup["bank"]+setup["pool"])


if __name__ == "__main__":
    controls()
