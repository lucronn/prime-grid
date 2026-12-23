"""Account for dyadic shifts in signed powers with arbitrary private gate reuse."""

from fractions import Fraction
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import ceil

from gfn_discovery_ladder_envelope import (
    BLOCKS, BUDGET, GOOD, PRICE, ROWS, TAG, TRIALS, WIDTH, YEAR,
    erasures, evaluate, marked, receipts, work,
)


LIMIT = 65_536
NEW_HALF = (1_526_902, 1_542_354)
THRESHOLDS = (24, 32, 48, 64, 80, 96, 112, 128)


def losses(limit):
    """Sum the cheapest entries of 3*j + 10*m over all nonnegative j,m."""
    prefix = [0]
    cost = 0
    while len(prefix) <= limit:
        # For fixed cost j = 7*cost mod 10, and the next j is ten later.
        first = 3*((7*cost) % 10)
        for _ in range((cost-first)//30+1):
            prefix.append(prefix[-1]+cost)
        cost += 1
    return prefix


LOSS = losses(LIMIT)


def capacity(t, b, k, threshold=0):
    """Maximum over ranks and the two merge cases, in tenths of a mark."""
    lo, hi = -1, t
    while hi-lo > 1:
        r = (lo+hi)//2
        old_slope = (k+1)*t-b-k-(k+2)*r
        if 10*old_slope+threshold*(k+1) > k*(LOSS[r+1]-LOSS[r]):
            lo = r
        else:
            hi = r
    plateau = (k+1)*(t-hi)+1
    many = 10*evaluate(t, hi, b, k, True)-k*LOSS[hi]-threshold*plateau
    if not threshold:
        return many
    # With fewer than M resets the sum of ages is at least (r²/M-r)/2.
    top = 10*threshold*((k+1)*t-b-k)-5*k*(1-threshold)
    spacing = 10*(threshold*(k+2)+k)
    r = max(0, min(t, -(-top//spacing)))
    few = 10*evaluate(t, r, b, k, True)-5*k*r*(r-threshold)//threshold
    return max(many, few)


def secant(w, k, marks, threshold):
    b = w + TAG + 1
    cap = marks*BLOCKS
    lo, hi = 0, LIMIT
    while hi-lo > 1:
        mid = (lo+hi)//2
        if capacity(mid, b, k, threshold) < 10*cap:
            lo = mid
        else:
            hi = mid
    before = capacity(lo, b, k, threshold)
    assert lo >= 1 and before < 10*cap <= capacity(hi, b, k, threshold)
    slope = max(Fraction(before-10*b, 10*lo), Fraction(cap-b, hi))
    assert before <= 10*(b+lo*slope) and cap <= b+hi*slope
    return slope


@lru_cache(maxsize=None)
def price(w, k, marks):
    b = w+TAG+1
    cap = marks*BLOCKS
    slope = min(secant(w, k, marks, m) for m in (0, *THRESHOLDS))

    def minimum(rows):
        required = marks*(GOOD-(ROWS-rows)*BLOCKS)
        return max(0, ceil((required-rows*b)/slope))

    paths = (BUDGET*slope+marks*(BLOCKS*ROWS-GOOD))//(cap-b)
    assert minimum(paths) <= BUDGET < minimum(paths+1)
    return paths, minimum


def odd_part(value):
    value = abs(value)
    return value//(value & -value) if value else 0


def ancestors(v, gates, n, resets, rank, frontier):
    """Suppress one-child ancestors by routing each outgoing edge to its next branch."""
    destination = {v: v}
    count = frontier[v]
    branches = splits = 0
    for u in range(max(n, v+1), 6):
        if not frontier[u]:
            continue
        a, b, _ = gates[u-n]
        if a in destination and b in destination:
            destination[u] = u
            branches += 1
            splits += destination[a] != destination[b]
        elif a in destination:
            destination[u] = destination[a]
        elif b in destination:
            destination[u] = destination[b]
    inside = len(resets.intersection(destination))
    assert inside <= 3*splits and len(resets)-inside <= rank-branches
    assert count**10 <= 1 << (10*branches-3*splits)
    assert count**10 <= 1 << (10*rank-len(resets))


def verify_circuits():
    graphs = merges = zero = splits = raw_failures = 0
    for n in (2, 3):
        options = []
        for i in range(n, 6):
            pairs = combinations_with_replacement(range(i), 2)
            options.append(tuple((a, b, sign) for (a, b), sign in product(pairs, (1, -1))))
        for gates in product(*options):
            # The two free heads are shifted independently on each gate.
            numbers = [3 << 5, -7 << 17, 5 << 22][:n]
            for i, (a, b, sign) in enumerate(gates):
                numbers.append(numbers[a]+sign*numbers[b]+(3 << i)-(7 << (4*i)))
            incoming = [[] for _ in range(6)]
            resets = set()
            history = {}
            coef = [0]*5+[1]
            frontier = [0]*5+[1]
            s = j = t = 0
            width = raw = 1
            for v in range(5, n-1, -1):
                if not frontier[v]:
                    continue
                if len(incoming[v]) >= 3 or len(set(incoming[v])) >= 2:
                    j += 1
                    merges += 1
                    resets.add(v)
                history[v] = resets.copy()
                assert j <= s
                assert abs(coef[v]) <= frontier[v]
                assert frontier[v]**10 <= 1 << (10*t-3*s)
                zero += coef[v] == 0
                width *= max(1, odd_part(coef[v]))
                raw *= max(1, abs(coef[v]))
                t += 1
                bound = 1 << (5*t*(t-1)-LOSS[t])
                assert width**10 <= bound
                raw_failures += raw**10 > bound
                a, b, sign = gates[v-n]
                s += a != b
                incoming[a].append(abs(coef[v]))
                incoming[b].append(abs(coef[v]))
                coef[a] += coef[v]
                coef[b] += sign*coef[v]
                frontier[a] += frontier[v]
                frontier[b] += frontier[v]
            splits += s
            z = sum(value != 0 for value in frontier[:n])
            rank = t-z+1
            for v, count in enumerate(frontier):
                if count:
                    ancestors(v, gates, n, history.get(v, resets), rank, frontier)
            limit = 10*evaluate(t, rank, 3+5+1, 2, True)-2*LOSS[rank]
            assert 10*marked(numbers[-1], 5) <= limit
            graphs += 1
    assert min(merges, zero, splits, raw_failures) > 0
    print("Graphs, merges, cancellations, splits, failed raw prefix bounds",
          graphs, merges, zero, splits, raw_failures)


def stage_control():
    """Long odd widths from recurring copies and products of 1+2^(m-1)."""
    for m in (2, 4, 8, 16, 32):
        r = m*m
        # The r stage gates feed a binary tree with r gates and r+1 leaves.
        coefficients = [1]+[0]*(3*r)
        for i in range(r):
            if i % m == 0:
                coefficients[i+m] += coefficients[i]
                coefficients[i+1] += coefficients[i]
            else:
                coefficients[i+1] += 2*coefficients[i]
        for j in range(r):
            coefficients[r+2*j+1] += coefficients[r+j]
            coefficients[r+2*j+2] += coefficients[r+j]
        for i, value in enumerate(coefficients):
            assert odd_part(value) == (1+2**(m-1))**min(i//m, m)
        old = r*(r-1)//2+r*(2*r+1)
        attained = sum(odd_part(v).bit_length()-1 for v in coefficients)
        assert 0 < old-attained <= r*(m-1)+m*(2*r+1)
        assert 10*(old-attained) >= LOSS[r]
        print("Stage size, floor of each width summed / previous ceiling", m, attained, old)


def controls():
    # A direct path to the last vertex plus a chain of doubled edges.
    for i in (4, 16, 64, 256):
        paths = [1]+[0]*i
        paths[1] = paths[i] = 1
        for j in range(1, i):
            paths[j+1] += 2*paths[j]
        assert odd_part(paths[i]) == 2**(i-1)+1
        assert odd_part(paths[i]) > 2**(i-1)
    for n in range(1, 14):
        best = 10*n*n
        for flags in product((0, 1), repeat=n-1):
            cost = age = merges = 0
            for reset in flags:
                merges += reset
                age = 0 if reset else age+1
                cost += 10*age+3*merges
            best = min(best, cost)
        assert LOSS[n] == best
    for t, b, k in product(range(48), (1, 9, 27, 128), range(18)):
        assert capacity(t, b, k) == max(
            10*evaluate(t, r, b, k, True)-k*LOSS[r] for r in range(t+1))
        if t <= 20:
            for m in (1, 2, 3, 5, 10, 24):
                direct = max(10*evaluate(t, r, b, k, True)-min(
                    k*LOSS[r]+m*((k+1)*(t-r)+1), 5*k*r*(r-m)//m) for r in range(t+1))
                assert capacity(t, b, k, m) == direct
    for w, marks in product((1, 4096, 16_384), (126_861, 118_400)):
        assert price(w, 0, marks)[0] == work(w, 0, marks, True)[0]
    print("Exact run optima n=1..13, all rank maxima t=0..47 and k=0 controls passed")


def campaign():
    for c, widen in ((1, 0), (8191, 369)):
        marks = WIDTH-erasures(c)
        for width in (1, 4096, 16_384):
            w = width+widen
            for index, (density, quota, old_half) in enumerate(TRIALS):
                for half in (old_half, NEW_HALF[index]):
                    original = improved = 0
                    while work(w, original, marks, True)[0] < half:
                        original += 1
                    while price(w, improved, marks)[0] < half:
                        improved += 1
                    last, minimum = price(w, improved-1, marks)
                    first = price(w, improved, marks)[0]
                    assert last < half <= first and improved >= original
                    _, base = work(w, 1, marks, True)
                    _, new = price(w, 1, marks)
                    assert new(half) >= base(half)
                    if width == 1:
                        assert min(secant(w, 1, marks, m) for m in THRESHOLDS) < secant(w, 1, marks, 0)
                    print("c, w, density, half, old/new last k, counts at k & k+1,"
                          " years at k, k1 gain %, k1 years at half & quota",
                          c, width, density, half, original-1, improved-1, last, first,
                          round(float(minimum(half)*PRICE/YEAR), 6),
                          round(100*(new(half)/base(half)-1), 6),
                          round(float(new(half)*PRICE/YEAR), 6),
                          round(float(new(quota)*PRICE/YEAR), 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable integer checks")
    receipts()
    controls()
    stage_control()
    verify_circuits()
    campaign()
