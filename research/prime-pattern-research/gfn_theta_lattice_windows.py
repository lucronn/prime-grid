"""Deterministic contiguous and affine row masks on the shift-80 board."""

from decimal import Decimal as D, getcontext
from functools import cache
from itertools import combinations, combinations_with_replacement
from math import comb, isqrt, prod

from gfn_theta_row_windows import average, lengths, lower, remainder, series


getcontext().prec = 60
N = 2053
M = 3974106
WIDTH = 2970
MAX = D("1.2")
TARGET = D(".500087571661")
GATE = 2*MAX**2/262141
SQUARE = D(M)/(2**22*262143)
LOSS = D(".0040042001")+GATE+SQUARE+D(N*1026)/2**128+D("1e-34")
SIZES = lengths(1024)


def rate(rho):
    return M*D("1.781072417990197")*40*rho/333192839


@cache
def even(mean):
    return (1+(-2*mean).exp())/2


def affine(t):
    assert all(N % d for d in range(2, isqrt(N)+1))
    assert len({pow(2, j, N) for j in range(N-1)}) == N-1
    powers = series(t, N)
    spread = D(".002")*MAX-MAX*MAX/N
    assert 2*MAX/N < D(".002")
    penalty = [remainder(k*t/N)*spread*k*(N-k)/(N*(N-1)) for k in range(2049)]
    base, cost = average(powers), average(penalty)
    for slopes in (1026, 64, 32, 16):
        def score(h):
            return 1-LOSS-base(h)-1026*cost(h)/slopes

        h = next((k for k in range(1, 1025) if score(k) >= TARGET), None)
        print("Affine", slopes, h, lower(score(h)) if h else "-", lower(score(1024)))
        common = {1026: 936, 64: 978, 32: 1022}.get(slopes)
        if common:
            assert score(common) >= TARGET
            print("Matched", common, lower(score(common-1)), lower(score(common)),
                  (common+1024)*WIDTH-1)
        if slopes == 1026:
            assert h is not None
            print("Affine fixed", [(k, lower(score(k))) for k in (920, 940, 960, 980, 1000)])
            print("Visit count", (h+1024)*WIDTH-1)


def cap_floor(t, c, h=1024):
    assert N*c >= t
    remaining = t-(N-h-1024)*c
    assert remaining > 0
    masses = []
    for size in sorted(lengths(h), reverse=True):
        x = min(c*size, remaining)
        masses.append(x)
        remaining -= x
    assert remaining == 0
    return 1-LOSS-prod(even(z) for z in masses)


def vertex(bounds):
    # Every vertex consists of flat runs pinned to endpoints.
    grid = sorted({bound for both in bounds for bound in both})
    table = {D(0): D(1)}
    for left, right in bounds:
        table = {x: max(weight*even(x-y) for y, weight in table.items() if y <= x)
                 for x in grid if left <= x <= right}
    return max(table.values())


def prefix_floor(t, endpoints, delta, omitted=None):
    bounds = []
    for count in endpoints:
        center = t*count/N
        left, right = max(D(0), center-delta), min(t, center+delta)
        if omitted is not None and count == endpoints[-1]:
            left = max(left, t-omitted)
        bounds.append((left, right))
    return 1-LOSS-vertex(bounds)


def last_pass(score, low, high):
    assert score(low) >= TARGET > score(high)
    while high-low > 1:
        k = (low+high)//2
        if score(k) >= TARGET:
            low = k
        else:
            high = k
    return low


def regular(t):
    covered = t-D(".005")
    energy = 1-LOSS-(-covered+D(".18")*covered**2).exp()
    assert energy >= TARGET
    print("Energy", lower(energy))
    for c in (D(".00045"), D(".0005"), 2043*MAX/M):
        print("Cap", float(c), lower(cap_floor(t, c)))
    last = last_pass(lambda k: cap_floor(t, D(k)/10**6), 420, 500)
    print("Cap ppm", last)
    h = next(k for k in range(850, 1025) if cap_floor(t, D(".00045"), k) >= TARGET)
    print("Short cap", h, lower(cap_floor(t, D(".00045"), h)), (h+1024)*WIDTH-1)
    print("Matched cap", [lower(cap_floor(t, D(".00045"), j)) for j in (1018, 1019)])
    three = [1024, 1536, 2048]
    full = [sum(SIZES[:i+1]) for i in range(len(SIZES))]
    for checkpoints in (three, full):
        for omitted in (None, D(".005")):
            deviation = D(".005") if omitted is None else D(".02")

            def score(delta):
                return prefix_floor(t, checkpoints, delta, omitted)

            assert score(deviation) >= TARGET
            print("Endpoint", len(checkpoints), omitted, lower(score(deviation)))
            largest = last_pass(lambda j: score(D(j)/1000), 0, 100)
            print("Largest deviation per thousand", largest)
    # Only the first checkpoint and the exact proportional omitted tail.
    z = t*1024/N
    failure = prod((1+(1-2*z/count)**count)/2 for count in (1024, 512))
    assert 1-failure < D(".5")
    print("Single checkpoint success", lower(1-failure))
    # Saturate the .0005 cap as far as possible, using one cell per row.
    c = D(".0005")
    left = t-5*c
    actual_miss = D(1)
    for b in SIZES:
        allocation = min(left, b*c)
        rows = int(allocation/c)
        rem = allocation-rows*c
        actual_miss *= (1+(1-2*c)**rows*(1-2*rem))/2
        left -= allocation
    print("Actual cap witness", lower(1-actual_miss))
    assert 1-actual_miss < D(".5")


def pairs(m, b, power):
    return sum(comb(j-1, power-2)*(b-j)*(m-j)
               for j in range(power-1, min(b, m)))


def root_limit():
    p = D(".002")
    q = 1-p
    m = 421
    assert rate(D(".99")) <= m*p < rate(D(1))
    marginal = p*m/N
    single = marginal*q**(m-1)
    hole = marginal*(1-(1-2*p)**(m-1))/2
    assert hole < single
    miss = q**m+5*single
    for k in (2, 4):
        charge = D(pairs(m, 1024, k))/N*p**k*q**(m-k)
        miss += charge
        print("Root", k, "charge", float(charge), "success upper", 1-miss)
    assert 1-miss+GATE+SQUARE < D(".5")
    print("Gate/square upper", 1-miss+GATE+SQUARE)
    # Distinct disjoint-arc argument valid at both rate floors.
    m = 425
    assert rate(D(1)) <= m*p
    none = q**(D(m*2048)/N)
    cost = p**2*q**(m-2)
    assert none*(-q.ln())*m/N > cost*comb(m, 2)/N
    miss = none+cost*(pairs(m, 1024, 2)+pairs(m, 512, 2))/N
    print("Disjoint upper", 1-miss)
    assert 1-miss+GATE+SQUARE < D(".5")


def tiny():
    geometry = 0
    for n, capacity in ((5, 2), (7, 3)):
        ground = set(range(n))
        choices = [set(s) for k in range(capacity+1) for s in combinations(ground, k)]
        for width in range(n+1):
            first = {(n-1+i) % n for i in range(width)}
            core = {(n-1+i) % n for i in range(capacity)}
            for even_branch in choices:
                for odd_branch in choices:
                    mistakes = len(first-odd_branch) + len(ground-first-even_branch)
                    slack = mistakes-(n-2*capacity)
                    assert len(core-(first-even_branch)) <= slack
                    geometry += 1
    checks = 0
    for n in (13, 17):
        for m in range(3, 7):
            for b in range(1, 7):
                for k in (2, 4):
                    actual = sum(comb(sum((i-start) % n < m for i in range(b)), k)
                                 for start in range(n))
                    assert actual == pairs(m, b, k)
                    checks += 1
    vertex_cases = 0
    grid = [D(i)/16 for i in range(5)]
    for centers in combinations(grid, 3):
        for width in grid[1:]:
            bounds = [(max(D(0), c-width), min(grid[-1], c+width)) for c in centers]
            brute = max(prod(even(a-b) for a, b in zip(row, (0,)+row))
                        for row in combinations_with_replacement(grid, 3)
                        if all(lo <= x <= hi for x, (lo, hi) in zip(row, bounds)))
            assert abs(vertex(bounds)-brute) < D("1e-52")
            vertex_cases += 1
    print("Small geometry, translations, vertex tests", geometry, checks, vertex_cases)


if __name__ == "__main__":
    tiny()
    root_limit()
    print("Loss", LOSS, "visits", (2048*WIDTH)-1)
    for rho in (D(1), D(".99")):
        t = rate(rho)
        print("Rate", rho, t)
        affine(t)
        regular(t)
