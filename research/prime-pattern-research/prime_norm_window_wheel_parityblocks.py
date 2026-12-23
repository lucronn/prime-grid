"""Budgeted block parity after two-coordinate sampling and a padded shuffle."""

from collections import Counter
from decimal import Decimal as D
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, gcd, isqrt

import prime_norm_window_wheel_twooffsets as draw


G, PAD = draw.G, draw.PAD
HALF = D(".5")
YEAR = draw.offset.caps.YEAR
PREVIOUS = D("5.2853007185062")
CURRENT = D("5.3223455492")


def partition(n, replies):
    """Return counts by length in the order small caps, shorter bulk, longer bulk."""
    assert replies <= n < 2**replies
    cap = 1
    while n >= replies*cap:
        yield cap, 1
        n -= cap
        replies -= 1
        if not replies:
            assert n == 0
            return
        cap *= 2
    base, extra = divmod(n, replies)
    assert 0 < base < cap
    yield base, replies-extra
    if extra:
        yield base+1, extra


def lengths(n, m):
    plan = [b for b, copies in partition(n, m) for _ in range(copies)]
    tail = 0
    for j, b in enumerate(plan):
        assert b <= 2**j and b-1 <= tail
        tail += b
    assert tail == n and len(plan) == m
    return plan[::-1]


def repeats(n, m):
    return sum(b*(b-1)*count for b, count in partition(n, m))


def descend(bits, plan):
    used = calls = start = 0
    for b in plan:
        used += b
        calls += 1
        if sum(bits[start:start+b]) % 2 == 0:
            start += b
            continue
        while b > 1:
            left = b//2
            used += left
            calls += 1
            if sum(bits[start:start+left]) % 2:
                b = left
            else:
                start += left
                b -= left
        assert bits[start]
        return start, used, calls
    return None, used, calls


def finite_checks():
    stats = Counter()
    for m in range(1, 6):
        minima = {}
        for sizes in product(*(range(1, 2**j+1) for j in range(m))):
            n = sum(sizes)
            penalty = sum(b*(b-1) for b in sizes)
            minima[n] = min(penalty, minima.get(n, penalty))
            stats["partitions"] += 1
        for n, best in minima.items():
            assert repeats(n, m) == best
            plan = lengths(n, m)
            if n > 11:
                continue
            cancellations = 0
            for bits in product((0, 1), repeat=n):
                selected, used, calls = descend(bits, plan)
                assert calls <= m and used <= n
                counts = []
                start = 0
                for b in plan:
                    counts.append(sum(bits[start:start+b]))
                    start += b
                j = sum(bits)
                hit = selected is not None
                assert hit == any(c%2 for c in counts)
                assert hit >= j-comb(j, 2)-sum(comb(c, 2) for c in counts)
                cancellations += int(j == 2 and not hit)
                stats["flags"] += 1
                stats["even nonempty"] += int(j and not hit)
            assert 2*cancellations == best
    _, used, calls = descend([0]*11+[1], [3]*4)
    assert used > 12 and calls > 4
    # The two real marks are adjacent before shuffling, with a dummy in the list.
    plan = lengths(7, 4)
    assert descend([1, 1, 0, 0, 0, 0, 0], plan)[0] is None
    misses = 0
    for perm in permutations(range(7)):
        misses += descend([i in (0, 1) for i in perm], plan)[0] is None
        stats["permutations"] += 1
    assert F(misses, stats["permutations"]) == F(repeats(7, 4), 7*6)
    print("checks", dict(stats), "shuffled cancellation", misses, "naive used", used, calls)


def norm_checks():
    for start in (501, 5008):
        stats = Counter()
        flags = []
        for j in range(start, start+320):
            n = 17+72*j
            if gcd(n, 5*7*11*13) > 1:
                continue
            prime = all(n%d for d in range(2, isqrt(n)+1))
            count = sum(isqrt(n-2*b*b)**2 == n-2*b*b for b in range(1, isqrt(n//2)+1))
            if count % 2 != prime:
                assert any(n%(d*d) == 0 for d in range(2, isqrt(n)+1))
                stats["odd repeat"] += 1
            flags.append(count % 2)
            stats["live"] += 1
            stats["prime"] += prime
        for offset in range(0, len(flags)-11, 11):
            row = flags[offset:offset+11]
            index, spent, calls = descend(row, lengths(11, 5))
            assert index is None or row[index]
            assert spent <= 11 and calls <= 5
            stats["panels"] += 1
        print("labels", start, dict(stats))


def budget():
    cash, _, _, _, jobs = draw.offset.cost(G, draw.B, False, False)
    more = G*498//8
    cash -= D(more)/10**9+D(more*(jobs+1))/draw.repack.TRANSPORT
    return cash-D(jobs*65536*G)/10**6


def transfer(error):
    # The centered input has sup norm 1/2. The two-axis operator costs 2 delta.
    rms = error/4
    signed = D(2)**-80+D(2)**-88
    debit = G*signed+comb(G, 2)*rms**2
    checks = clipped = 0
    for g in (2, 3, 16):
        for k in range(1, 15):
            floor = F(k, 16)
            for j in range(-32, 33):
                shift = F(j, 32)
                actual = max(0, floor+shift)
                if actual > 1:
                    continue
                lower = 1-(1-floor)**g+g*(1-floor)**(g-1)*shift-comb(g, 2)*shift**2
                assert 1-(1-actual)**g >= lower
                checks += 1
                clipped += actual == 0
    print("clipped Taylor checks", checks, clipped, "debit", f"{debit:.12g}")
    assert debit < D("1.60e-19")
    return debit


def main():
    a, d, loss, error = draw.constants()
    debit = loss+transfer(error)
    assert a > 4*235000*d

    def net(n, m):
        score = a*n-d*(n*(n-1)+repeats(n, m))
        return 1-(1-score)**G-debit

    cash = budget()
    candidates = []
    for m in range(18, 1025):
        low, high = 226000, 235000
        assert net(low, m) < HALF
        if net(high, m) < HALF:
            continue
        while high-low > 1:
            middle = (low+high)//2
            if net(middle, m) < HALF:
                low = middle
            else:
                high = middle
        n = high
        biggest = max(b for b, _ in partition(n, m))
        control = D(G*n+biggest)/10**6+D(G*(n+m))/draw.repack.TRANSPORT
        candidates.append((m, n, cash-control))
        if m in (18, 32, 64, 128, 256, 512, 1024):
            print("fixed m k total and net", m, n, G*n, f"{net(n, m):.14f}")
    print("feasible", len(candidates), "cash", cash)
    for quote in (D(".01"), D(1), D(10), D(100)):
        def available(cell):
            m, n, free = cell
            return (free-G*m*quote)/(G*n)
        cell = max(candidates, key=available)
        m, n, free = cell
        plan = lengths(n, m)
        charge = free-G*m*quote
        assert net(n-1, m) < HALF <= net(n, m)
        print("price, m, K, calls and slots", quote, m, n, G*m, G*n)
        print("lengths", sorted(Counter(plan).items()), "same block", repeats(n, m)/(n*(n-1)))
        conservative = net(n, m)+debit-loss-G*error/4
        print("previous, net and first-order", f"{net(n-1, m):.15f}", f"{net(n, m):.15f}",
              f"{conservative:.15f}")
        print("downstream, rate", f"{charge:.6f}", f"{available(cell):.12f}")
        for reference in (PREVIOUS, CURRENT):
            saved = charge-G*n*reference
            print("reference, saved, %, ratio, speed needed %", reference, f"{saved:.5f}",
                  f"{100*saved/YEAR:.9f}", f"{YEAR/(YEAR-saved):.10f}",
                  f"{100*(reference/available(cell)-1):.8f}")


if __name__ == "__main__":
    finite_checks()
    norm_checks()
    main()
