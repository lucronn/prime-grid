"""Upper bounds for noisy adaptive XORs by the leaf-union failure profile."""

from fractions import Fraction
from itertools import product
from time import process_time

from flint import arb, ctx

from proth_diffusion_fareyadaptive import N, P, balanced, even


DEPTH = 20


def profile(depth, k, missing, p):
    """Failure lower bound in the sparse regime, extended to the last level by minimization."""
    q = 1-p
    failure = q**((k << depth)-missing)
    for j in range(depth):
        size = max(0, (k << j)-missing)
        failure *= even(size, p)/q**size
    return failure


def minimum(depth, k, p):
    """Successive profile ratios are nondecreasing. Certify each bisection decision."""
    lo, hi = 0, k << (depth-1)
    while lo < hi:
        i = (lo+hi)//2
        before = profile(depth, k, i, p)
        after = profile(depth, k, i+1, p)
        if before < after:
            hi = i
        else:
            assert before > after
            lo = i+1
    return lo, profile(depth, k, lo, p)


def noisy(depth, cap, total, error):
    return (1-error)**(depth-1)*((1-2*error)*cap+error*total)


def crossing(cap, total):
    """Strict comparison at consecutive grid points bracketing the 50% crossing."""
    scale = 10**15
    lo, hi = 0, scale//2
    assert total < (DEPTH+1)*cap
    while hi-lo > 1:
        mid = (lo+hi)//2
        if noisy(DEPTH, cap, total, arb(mid)/scale) > arb(1)/2:
            lo = mid
        else:
            hi = mid
    assert noisy(DEPTH, cap, total, arb(lo)/scale) > arb(1)/2
    assert noisy(DEPTH, cap, total, arb(hi)/scale) < arb(1)/2
    return lo, hi


def certify():
    p = arb(P.numerator)/P.denominator
    for k in (7, 12):
        size = k << DEPTH
        assert size <= N and size*P/2 <= 1
        missing, failure = minimum(DEPTH, k, p)
        cap = 1-failure
        coverage = 1-(1-p)**size
        total = (1 << DEPTH)*(1-(1-p)**k)
        assert cap < coverage and cap < total
        if k == 7:
            assert missing == 0 and size*P <= 1
            assert cap.overlaps(balanced(DEPTH, k, p))
        print("K, minimizing deficit, cap, mass", k, missing, cap.str(19), total.str(19))
        print("Crossings in units of 1e-15, profile and coverage",
              crossing(cap, total), crossing(coverage, total))


def tiny():
    """Optimize two noisy adaptive questions for each four-leaf equality pattern."""
    patterns = [
        labels for labels in product(range(4), repeat=4)
        if tuple(dict.fromkeys(labels)) == tuple(range(len(set(labels))))
    ]
    assert len(patterns) == 15
    signs = [[(x & mask).bit_count() % 2 for x in range(16)] for mask in range(16)]
    scans = 0
    for denominator in (4, 2):
        p = Fraction(1, denominator)
        cap = 1-min(profile(2, 1, i, p) for i in range(3))
        weights = [(denominator-1)**(4-x.bit_count()) for x in range(16)]
        for flips in (0, 1, 4):
            transition = (8-flips, flips)
            for labels in patterns:
                optimal = 0
                for root in signs:
                    total = 0
                    for a in (0, 1):
                        left, right = labels[2*a:2*a+2]
                        base = [weights[x]*transition[root[x] ^ a] for x in range(16)]
                        total += max(sum(
                            base[x]*(transition[child[x]]*((x >> left) & 1)
                                     + transition[1-child[x]]*((x >> right) & 1))
                            for x in range(16)) for child in signs)
                    optimal = max(optimal, total)
                success = Fraction(optimal, denominator**4*64)
                assert success <= noisy(2, cap, 4*p, Fraction(flips, 8))
                if flips == 0 and denominator == 4:
                    assert 1-success >= profile(2, 1, 4-len(set(labels)), p)
                if flips == 4:
                    assert success == p
                scans += 1
    print("Tiny optimized decoder comparisons", scans)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 192
    start = process_time()
    certify()
    tiny()
    print("CPU seconds", round(process_time()-start, 4))
