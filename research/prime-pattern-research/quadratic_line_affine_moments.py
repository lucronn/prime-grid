"""Binary affine parity draws, corrected six moments and exact prefix costs."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
from math import comb, prod

from cycle_bit import SQUARE_SECONDS
from quadratic_line_bch import RISK, binomial, chance, linear
from quadratic_line_cubes import BAND, INDEX_BITS, U, W
from quadratic_line_fourth import balanced, capacities
from quadratic_line_start import K_BITS
from smooth import row_rank


EPS = Q(".000028")
LOW, HIGH = (m/W for m in BAND)
FIELD_SIZE = 1 << 21


def gray(i):
    return i ^ (i >> 1)


def even_tuples(n, j):
    if j == 4:
        return 3*n*n-2*n
    assert j == 6
    return 15*n**3-30*n*n+16*n


def zero_tuples(n, j):
    """Number of ordered j-tuples in [0,n) with XOR zero, allowing repeats."""
    if n == 0:
        return 0
    h = 1 << (n.bit_length()-1)
    tail = n-h
    mixed = sum(comb(j, k)*tail**k*h**(j-k-1) for k in range(0, j, 2))
    return mixed+zero_tuples(tail, j)


@cache
def circuits(n):
    """Four-circuits, six-circuits, and six-sets in a three-dimensional flat."""
    planes = (zero_tuples(n, 4)-even_tuples(n, 4))//24
    six = (zero_tuples(n, 6)-even_tuples(n, 6)-(360*n-960)*planes)//720
    triples = 0
    for j in range(n.bit_length()):
        h = 1 << j
        blocks, tail = divmod(n, 2*h)
        pairs = blocks*h+max(0, tail-h)
        triples += h*comb(pairs, 3)
    return planes, six, triples


def rank_controls():
    stats = Counter()
    for n in range(1, 17):
        actual = Counter()
        for size in range(1, 7):
            for points in combinations([gray(j) for j in range(n)], size):
                rank = row_rank([1+2*v for v in points])
                stats[size, rank] += 1
                if rank == size:
                    continue
                total = 0
                for v in points:
                    total ^= v
                if size == 6 and rank == 4:
                    assert total and all(v ^ total in points for v in points)
                actual[size, rank, total == 0] += 1
        planes, six, triples = circuits(n)
        expected = Counter({(4, 3, True): planes, (5, 4, False): planes*(n-4),
                            (6, 5, True): six, (6, 4, False): triples,
                            (6, 5, False): planes*comb(max(n-4, 0), 2)-3*triples})
        # Five addresses can have XOR zero depending on the location of the fifth.
        actual[5, 4, False] += actual.pop((5, 4, True), 0)
        assert actual == expected
    print("Address sets and ranks", sum(stats.values()), dict(stats))


def correlations(flags):
    q = len(flags)
    p = Q(sum(flags), q)
    autocorr = [Q(sum(flags[x]*flags[x ^ d] for x in range(q)), q) for d in range(q)]
    spectrum = [Q(sum(f*(-1)**((x & s).bit_count()) for x, f in enumerate(flags)), q)
                for s in range(q)]
    alpha = sum(v*v for v in autocorr)/q
    assert alpha == sum(c**4 for c in spectrum)
    beta = sum(c**6 for c in spectrum)
    central = sum((v-p*p)**3 for v in autocorr)/q
    assert 0 <= central <= (p-p*p)*(alpha-p**4)
    return p, alpha, beta, central


def four_factor(n, p):
    return 1-2*(n-4)*p+4*comb(max(0, n-4), 2)*p*p


def correction(n, p, planes, six, triples, excess4, excess6, central):
    return (8*planes*four_factor(n, p)*excess4
            +32*six*excess6+32*triples*central)


def recover(route, flags):
    """Known odd interval. Ask for the shorter half, carrying the unqueried parity."""
    lo, hi, visits = 0, len(route), 0
    while hi-lo > 1:
        mid = (lo+hi)//2
        visits += mid-lo
        if sum(flags[i] for i in route[lo:mid]) % 2:
            hi = mid
        else:
            lo = mid
    assert visits+1 <= len(route) and flags[route[lo]]
    return route[lo]


def seed_controls():
    stats = Counter()
    size = 8
    for marked in ((0,), (0, 1), (0, 1, 2, 3), (0, 1, 2, 4)):
        flags = [int(i in marked) for i in range(size)]
        p, alpha, beta, central = correlations(flags)
        assert alpha > EPS*p**3
        hist = [Counter() for _ in range(size+1)]
        for offset, *columns in product(range(size), repeat=4):
            current = offset
            route = []
            for j in range(size):
                if j:
                    current ^= columns[(j & -j).bit_length()-1]
                assert current == offset ^ linear(columns, gray(j))
                route.append(current)
                hits = sum(flags[i] for i in route)
                hist[j+1][hits] += 1
                stats["prefixes"] += 1
                stats["with repeats"] += len(set(route)) < len(route)
                if hits % 2:
                    recover(route, flags)
                    stats["recoveries"] += 1
        for n in range(1, size+1):
            planes, six, triples = circuits(n)
            excess = alpha-p**4
            moments = [comb(n, j)*p**j for j in range(7)]
            moments[4] += planes*excess
            moments[5] += planes*(n-4)*p*excess
            moments[6] += (planes*comb(max(0, n-4), 2)*p*p*excess
                           +six*(beta-p**6)+triples*central)
            for j, predicted in enumerate(moments):
                assert predicted == Q(sum(comb(h, j)*c for h, c in hist[n].items()), size**4)
                stats["factorial moments"] += 1
            exact = Q(sum(c for h, c in hist[n].items() if h % 2), size**4)
            loss = correction(n, p, planes, six, triples, excess, beta-p**6, central)
            floor = (1-binomial(n, p, 6))/2-loss
            assert exact >= floor == (1-sum((-2)**j*v for j, v in enumerate(moments)))/2
            stats["invalid tiny debit"] += exact < odd_floor(n, p, "exact")
            stats["iid disagreements"] += exact != (1-(1-2*p)**n)/2
        print("Marked set, full odd probability, iid", marked, exact, (1-(1-2*p)**size)/2)
    assert stats["invalid tiny debit"] and stats["iid disagreements"]
    print("Seed law controls", dict(stats))


@cache
def odd_floor(n, p, method):
    clean = (1-binomial(n, p, 6))/2
    x = n*(HIGH if method == "opposite" else p)
    if method in ("opposite", "initial"):
        return clean-EPS*(x**3/3+Q(2, 45)*(16*x**5+15*x**4))
    if method == "ceiling":
        counts = Q(n**3, 24), Q(n**5, 720), Q(n**4, 48)
    else:
        assert method == "exact"
        counts = circuits(n)
    return clean-correction(n, p, *counts, EPS*p**3, EPS*p**5, EPS**2*p**4)


def floor_for(sizes, method):
    assert max(sizes) <= FIELD_SIZE
    return 1-prod(1-odd_floor(n, LOW, method) for n in sizes)-RISK*sum(sizes)/W


def schedule(total):
    caps = [min(FIELD_SIZE, n) for n in capacities(23, 6)]
    return balanced(caps, total)


def crossing(method):
    left, right = 0, 6_000_000
    while right-left > 1:
        mid = (left+right)//2
        if floor_for(schedule(mid), method) >= Q(1, 2):
            right = mid
        else:
            left = mid
    before = floor_for(schedule(left), method)
    after = floor_for(schedule(right), method)
    assert before < Q(1, 2) <= after
    print("Balanced threshold", method, right, float(before), float(after))
    return right


def price(sizes):
    slots = sum(sizes)
    word = INDEX_BITS//8
    seed = sum(n.bit_length() if n & (n-1) == 0 else n.bit_length()+1 for n in sizes)*word
    paths = []
    for i, n in enumerate(sizes):
        # Floor-half queries cost at most n-1 scans plus a final reconstruction.
        visits = sum(sizes[:i])+(n if i+1 < len(sizes) else 0)+n
        paths.append(visits)
        depth = min(i+1, len(sizes)-1)+(n-1).bit_length()
        assert depth <= 23
    assert max(paths) <= slots
    # Stream Gray words in place. Allow starts from scratch at 23 calls and reconstruction.
    traffic = seed+(3*max(paths)+24*(2+3*21))*word
    print("Seeds, peak stored block and two buffers, visits, bytes and GB/s at 1 ms",
          seed, 24*word, paths, traffic, traffic/(slots*10**6))
    for extra in (Q(), SQUARE_SECONDS):
        path = (4*K_BITS-1)*SQUARE_SECONDS+(4*K_BITS-2*U+1)*extra
        spare = 290*86400-2*path-Q(slots, 1000)
        print("Proof days, days per query, seconds per slot",
              float(path/86400), float(spare/(23*86400)), float(spare/slots))


def target():
    assert FIELD_SIZE*HIGH == Q(".325")
    for method in ("opposite", "initial", "ceiling", "exact"):
        crossing_value = crossing(method)
    assert crossing_value <= 5_844_925
    q = FIELD_SIZE
    for sizes in (schedule(crossing_value), schedule(6_000_000), [q, q, q//2, q//2]):
        exact = floor_for(sizes, "exact")
        print("Lengths, corrected, six-wise, iid lower, margin per call",
              sizes, float(exact), float(chance(sizes, 6)), float(chance(sizes, 14, "iid")),
              float((exact-Q(1, 2))/23))
        print("First prefix circuits", circuits(sizes[0]))
        price(sizes)


if __name__ == "__main__":
    rank_controls()
    seed_controls()
    target()

