"""Independent finite checks of the projection and angular covering inequalities."""
from math import gcd, isqrt, prod

import numpy as np
from flint import arb, ctx, fmpz

from grid_circle_farey import directions

NORMS = (17, 137, 257)
LOCAL = {2: 10, 3: 6, 5: 4, 7: 3, 11: 2, 13: 2, 19: 2}
PRODUCTS = ((8, 3, 5), (9, 25), (8, 9, 5), (8, 9, 7), (8, 3, 25),
            (27, 5, 7), (16, 9, 5), (25, 169))


def conic(n, modulus):
    """List points by joining equal square residues, preserving every lift."""
    roots = [[] for _ in range(modulus)]
    for y in range(modulus):
        roots[y*y % modulus].append(y)
    pairs = [(x, y) for x in range(modulus) for y in roots[(n-x*x) % modulus]]
    return np.array(pairs, dtype=np.int64).T


def peak_counts(n, ambient, s):
    # A primitive normal has a unit coordinate locally. Swap coordinates if
    # necessary and scale by that unit's inverse. CRT combines local slopes.
    x, y = conic(n, ambient)
    x %= s
    y %= s
    peaks = np.empty(s, dtype=np.int64)
    for slope in range(s):
        values = (x+slope*y) % s
        peaks[slope] = np.bincount(values).max()
    fixed = int(np.count_nonzero((x+4*y-17) % s == 0))
    return peaks, len(x), fixed, len(np.unique(x*s+y))


def check_local():
    cases = slopes = even_equalities = uneven = 0
    for n in NORMS:
        for p, max_power in LOCAL.items():
            assert gcd(p, n) == 1
            for exponent in range(1, max_power+1):
                s = p**exponent
                for lift in (1, p, p*p):
                    peaks, total, fixed, support = peak_counts(n, s*lift, s)
                    peak = int(peaks.max())
                    cases += 1
                    slopes += s
                    if p == 2:
                        if exponent >= 2 and lift > 1:
                            assert support == s and total == 2*s*lift
                            uneven += 1
                        assert peak**2*s <= 8*total**2
                    else:
                        chi = 1 if p % 4 == 1 else -1
                        assert total == (p-chi)*(s//p)*lift
                        assert support*lift == total
                        assert peak**2*s*(p-1)**2 <= (p*total)**2
                    if n == 17 and exponent % 2 == 0:
                        # The normal (1,4) is radial at (1,4). Test b=17.
                        if p == 2:
                            assert 2*fixed*isqrt(s) == total
                        else:
                            assert fixed == lift*isqrt(s)
                            if p % 4 == 1:
                                assert fixed*isqrt(s)*(p-1) == p*total
                        even_equalities += 1
    print("Local cases / slopes / restricted 2-adic supports / radial equalities",
          cases, slopes, uneven, even_equalities)


def check_products():
    cases = slopes = sharp = 0
    prime_of = {p**e: p for p, limit in LOCAL.items() for e in range(1, limit+1)}
    for factors in PRODUCTS:
        s = prod(factors)
        phi = prod(a-a//prime_of[a] for a in factors)
        for n in NORMS:
            for lift in (1, prime_of[factors[0]]):
                peaks, total, fixed, _ = peak_counts(n, s*lift, s)
                reference = np.ones(s, dtype=np.int64)
                for i, q in enumerate(factors):
                    local, _, _, _ = peak_counts(n, q*lift if i == 0 else q, q)
                    reference *= np.tile(local, s//q)
                assert np.array_equal(peaks, reference)
                assert int(peaks.max())**2*phi**2 <= 64*s*total**2
                if n == 17 and factors == (25, 169):
                    assert fixed*phi == total*isqrt(s)
                    sharp += 1
                cases += 1
                slopes += s
    print("Composite cases / slopes / sharp odd products", cases, slopes, sharp)


def farey_cost(n):
    h = int(fmpz(n).root(6))
    denom = (h+1)**2
    costs = {1: 0, 120: 0}
    for v, d, left, ld, right, rd in directions(h):
        # Verify the projections on both mediant endpoints exactly.
        assert denom*(d*left-v*ld)**2 <= left**2+ld**2
        assert denom*(d*right-v*rd)**2 <= right**2+rd**2
        square = n*(v*v+d*d)
        lo = isqrt((denom*square-n-1)//denom)+1
        hi = isqrt(square)
        for s in costs:
            first = lo+(d+4*v-lo) % s
            costs[s] += 1+max(0, (hi-first)//s+1)
    for s, cost in costs.items():
        assert cost**3*(384*s)**2 >= n
    print("Farey order / plain cost / one class modulo 120", h, *costs.values())


def prize_bounds():
    # Use logs so that no prize-sized mantissas or enumerations are needed.
    log2 = arb(2).log()
    low, high = 166096404, 166096450
    ell = (high*log2).log()
    assert low*log2 > 10**8
    assert arb.const_euler().exp()*(1+arb("0.2")/arb(10**8).log()**2) < 2
    majorant = 2*(1+ell)*(2/ell).exp()
    assert majorant < 64
    # Derivative of log(majorant(s)/sqrt(s)) with respect to log s
    # is at most 1/log s - 1/2 on this whole tail.
    assert (low*log2).log() > 1 and 1/(low*log2) < arb("0.5")
    cell_log = arb(low)/2-arb(8*4*8*64).log()/log2
    plain_log = (low-arb(384*120).log()/log2)*2/3
    assert cell_log > 83048187 and plain_log > 110730925
    print("Majorant / log2 bounds for cells and fixed wheel", majorant, cell_log, plain_log)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    check_local()
    check_products()
    for power in (18, 24, 30, 36, 42):
        farey_cost(17+120*((1 << power)//120))
    prize_bounds()
