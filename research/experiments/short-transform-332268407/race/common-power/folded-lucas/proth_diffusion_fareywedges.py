"""Combine four heights using eight linear tests on differences of squares."""

from functools import cache
from math import isqrt
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_fareyforest import (
    HEIGHTS, alternatives, evaluate, indexed, inserted, reversal, square_rows,
)
from proth_diffusion_fareywall import rows, strict_counts
from proth_diffusion_squarerange import prime_table, roots
from proth_diffusion_walk import divisors


PAIRS = ((1, 1), (1, 3), (1, 5), (1, 7), (3, 1), (5, 1), (7, 1))


def signed(t, k):
    """Use the positive-definite determinant bound even when some coordinates are negative."""
    x, y, z = t
    determinant = x*y+x*z+y*z
    E = y+z
    assert determinant > 0 and E > 0
    K = 1 << k
    count = 0
    for A in range(1, isqrt(((K*E)**2-1)//determinant)+1, 2):
        bound = isqrt((K*E)**2-A*A*determinant-1)
        for s in range((-bound-A*y-1)//E+1, (bound-A*y)//E+1):
            C, rem = divmod(s*s-K*K, A)
            if rem:
                continue
            rho = A*(x+y)+2*s*y+C*E
            assert rho < 0
            if rho % 32 in (1, 31):
                count += 1
    return count


def certificate():
    states = [(x, y, z) for x in range(1, 32, 2)
              for y in range(0, 32, 2) for z in range(0, 32, 2)]
    assert len(states) == 4096
    assert all(reversal(t, 4) == 0 for t in states)
    print("All odd-even-even reversal states", len(states))
    checked = 0
    for p in HEIGHTS:
        for level in (2, 3, 4):
            actual = sorted((x, y, z) for x, y, z in inserted(p, level) if y == z)
            for k in (3, 4, 5):
                counts = []
                for root in actual:
                    left, right = alternatives(*root)
                    assert signed(left, k) % 2 == signed(right, k) % 2
                    counts.append(signed(left, k) % 2)
                    checked += 1
                nominal = []
                for d in sorted({1, p}):
                    x = (p//d << (2*level-2))-d
                    left, right = alternatives(x, 2*d, 2*d)
                    assert signed(left, k) % 2 == signed(right, k) % 2
                    nominal.append(signed(left, k) % 2)
                    if x < 0:
                        i, a, b = right
                        assert (i+2*a, -a, b+2*a) == alternatives(-x, 8, 8)[1]
                        assert signed(right, k) == signed((i+2*a, -a, b+2*a), k)
                assert counts == nominal[::-1]
    print("First-child comparisons", checked)


def by_divisors(h):
    """Reference implementation factoring each positive difference separately."""
    def pairs(n):
        return divisors([(int(q), int(e)) for q, e in fmpz(n).factor()])

    N = 1 << h
    hits = [0]*8
    for i in range(1, N):
        n = (N-i)*(N+i)
        for v in pairs(n//(n & -n)):
            m4 = 4*(n//v)
            for index, (u, w) in enumerate(PAIRS):
                value = u*v-w*m4
                hits[index] += value > 0 and value % 32 in (1, 31)
    for j in range(1, 4*N, 2):
        n = (4*N-j)*(4*N+j)
        for v in pairs(n):
            value = v-5*(n//v)
            hits[-1] += value > 0 and value % 64 in (2, 62)
    return hits


@cache
def classes(a, stage):
    """Write j = X*r + A*lambda and choose one sign of lambda."""
    data = []
    for index, (u, w) in enumerate(PAIRS):
        good = [l for l in range(1, 8, 2) if a*(u*l*l+(w << (2*stage+2))) % 32 in (1, 31)]
        assert len(good) <= 1
        if good:
            data.append((index, u, w, good[0]))
    return data


@cache
def extra_class(a):
    good = [l for l in range(1, 16, 2) if a*(l*l+5) % 64 in (2, 62)]
    assert len(good) == 1
    return good[0]


def signed_interval(J, step, constant, positions):
    """Exact number in [-J,J] including full periods."""
    full, limit = divmod(J, step)
    total = 2*full*len(positions)
    for pos in positions:
        x = (pos+constant) % step
        total += (x <= limit)+(step-x <= limit)
    return total


def shared(h):
    """One root set per odd denominator, shared over all heights and scales."""
    assert h >= 9
    N = 1 << h
    limit = isqrt((16*N*N-1)//5)
    table = prime_table(limit)
    hits = [0]*8
    root_count = 0
    for A in range(1, limit+1, 2):
        units = roots(1, A, table)
        root_count += len(units)
        square = A*A
        a = A % 32
        positions = [(4*N*r) % (32*A) for r in units]
        J = isqrt(16*N*N-5*square-1)
        hits[-1] += signed_interval(J, 32*A, extra_class(a)*A, positions)
        X = N
        scale = 4
        t = 0
        while scale*square < 7*X*X:
            positions = [(X*r) % (16*A) for r in units]
            for index, u, w, l in classes(a, min(t, 2)):
                bound = X*X-(w*scale*square)//u-1
                if bound >= 1:
                    hits[index] += signed_interval(isqrt(bound), 16*A, l*A, positions)
            X //= 2
            scale *= 4
            t += 1
    return hits, root_count


def check():
    for h in range(9, 14):
        expected = by_divisors(h)
        actual, _ = shared(h)
        assert expected == actual
        if h <= 10:
            assert signed((1, 2, 6), h) == actual[-1]
        for index, p in enumerate(HEIGHTS):
            subtotal = actual[index]
            if index:
                subtotal += actual[index+3]
            if p == 5:
                subtotal += actual[-1]
            assert subtotal % 2 == evaluate(p, h-2, 3) % 2
        assert sum(actual) % 2 == 1 ^ (sum(strict_counts(h)) % 2)
        print("h, all eight counts", h, actual)


def compare():
    for h in (13, 14, 15):
        classes.cache_clear()
        extra_class.cache_clear()
        start = process_time()
        hits, count = shared(h)
        shared_time = process_time()-start
        start = process_time()
        strict = strict_counts(h)
        strict_time = process_time()-start
        rows.cache_clear()
        square_rows.cache_clear()
        indexed.cache_clear()
        start = process_time()
        prior = evaluate(1, h-2, 3, all_heights=True)
        indexed_time = process_time()-start
        assert sum(hits) % 2 == 1 ^ (sum(strict) % 2) == 1 ^ (prior % 2)
        print("h, roots, bit, shared, strict and indexed CPU seconds", h, count,
              sum(hits) % 2, round(shared_time, 5), round(strict_time, 5), round(indexed_time, 5))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    certificate()
    check()
    compare()
    print("CPU seconds", round(process_time()-start, 4))
