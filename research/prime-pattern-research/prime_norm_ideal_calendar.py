"""Two-bit localization on two independent pairs of padded progressions."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import comb

from prime_norm_budget import ALLOWANCES, K_LOG, LENGTH
from prime_norm_saturated import HIT, TARGET, UPPER, skip_cap


MEAN = F(".26347447784")
PAIR = F(".06941920653")
EXTRA = F(".000000156412")
LOSS = F(".002002")+F(1, 2**60)


def choose(hits, size, mode):
    """Return one address using only weighted interval sums of the input marks."""
    start = calls = intervals = 0
    if mode == "main":
        calls, intervals = 1, 2
        total = len(hits) % 4
        if total == 0:
            return None, calls, intervals
        if total in (2, 3):
            size //= 4
            answer = sum((1, -1, 0, 0)[i//size] for i in hits) % 4
            calls += 1
            intervals += 2
            if answer == 2:
                return -1, calls, intervals
            if answer == 3:
                start = size
    while size > 1:
        quarter = size//4
        digit = sum((i-start)//quarter for i in hits if start <= i < start+size) % 4
        start += digit*quarter
        size = quarter
        calls += 1
        intervals += 3
    return start, calls, intervals


def within(hits, size, main):
    if main:
        counts = Counter(min(2, 4*i//size) for i in hits)
    else:
        counts = Counter(int(i >= size//4) for i in hits)
    return sum(comb(n, 2) for n in counts.values())


def toy(fallback):
    stats = Counter()
    for size in (4, 16):
        depth = (size.bit_length()-1)//2
        for z in range((size if size == 4 else 3)+1):
            for hits in combinations(range(size), z):
                for main in (False, True):
                    output, calls, intervals = choose(hits, size, "main" if main else "fallback")
                    assert calls <= depth+main and intervals <= 3*depth+2*main
                    lost = within(hits, size, main)
                    if main:
                        actual = fallback if output is None else int(output in hits)
                        bound = fallback+(1-fallback)*(z-comb(z, 2))-lost
                    else:
                        actual = int(output in hits)
                        bound = z-comb(z, 2)-lost
                    assert actual >= bound
                    if z in (1, 2) and not lost:
                        assert output in hits
                    if main and z == 3 and not lost:
                        stats["protected triples"] += 1
                        assert output in hits
                    stats["pointwise"] += 1
                    stats["pair misses"] += int(z == 2 and output not in hits)
    size = 4**11
    assert size == 2*(LENGTH+1)
    points = (0, 1, size//4-1, size//4, size//2-2, size//2, 3*size//4, size-2)
    for i in points:
        for mode in ("main", "fallback"):
            output, calls, intervals = choose([i], size, mode)
            assert output == i and calls <= 11+(mode == "main")
            assert intervals <= 33+2*(mode == "main")
            stats["large singletons"] += 1
    for z in (2, 3):
        for hits in combinations(points, z):
            for main in (False, True):
                if not within(hits, size, main):
                    answer, calls, intervals = choose(hits, size, "main" if main else "fallback")
                    assert answer in hits and calls <= 11+main and intervals <= 33+2*main
                    stats["large protected"] += 1
    # A duplicate index encodes a composite carrying residue two.
    assert choose([0, 0, 5], 16, "main")[0] not in (5,)
    assert stats["pair misses"] and stats["protected triples"]
    print("decoder", dict(stats))


def capped():
    h = F(".000004743")
    best = None
    for q in range(3, 13):
        def floor(width):
            single = max(0, HIT-h*(width-1))
            return 1-(1-single)**q-LOSS

        low, high = 1, LENGTH
        while high-low > 1:
            mid = (high+low)//2
            if floor(mid) >= TARGET:
                low = mid
            else:
                high = mid
        assert floor(low) >= TARGET > floor(high)
        cap, width = min((skip_cap(q, w), w) for w in range(1, low+1))
        offer = cap, q, width, floor(width)
        if best is None or offer < best:
            best = offer
    print("exact singleton cap, reads, width, floor", *best[:3], float(best[3]))


def prices():
    pair = max(PAIR, UPPER**2)
    capacity = 2*pair*F(LENGTH+1, LENGTH)**2
    fallback = 2*MEAN-F(13, 8)*capacity
    gross = fallback+(1-fallback)*(2*MEAN-capacity)-F(3, 8)*capacity
    net = gross-4*EXTRA-LOSS
    upper = 1-(1-UPPER)**2*(1-2*UPPER/LENGTH)
    assert 4**11 == 2*LENGTH+2
    assert 0 < fallback < F(2, 3) and net > TARGET and upper < F(".458")
    print("pair capacity, fallback, gross, net, eleven ceiling",
          *map(float, (capacity, fallback, gross, net, upper)))
    print("packed random bytes", (4*(64*K_LOG+K_LOG-35)+7)//8)
    for queries in (12, 35):
        print("queries, hours/query", queries,
              [int(t*100//(3600*queries))/100 for t in ALLOWANCES])
    # For parity it suffices to charge fourth powers and the sparse cube family.
    parity = LENGTH*(F(1, 3*2**63)+F(1, 2**200))/F(".803")
    assert parity < F("9.45e-14")
    print("one-row parity composite upper", float(parity))
    return fallback


if __name__ == "__main__":
    toy(prices())
    capped()
