"""Ranks and costs for termwise matching of local exponent residues."""

from itertools import combinations
from math import gcd, prod

from prime_cache_period import H, forbidden, primes_through
from prime_cache_period_check import product, projected


def channels(p, original=False):
    if p == 3:
        return 1
    split = 1 if p % 3 == 1 else -1
    axes = 2 if p % 12 in (5, 7) else 4*int(original)
    return (p-split+axes)//4


def cost(wheel, count):
    # L is the first power of two at least X/(32*wheel).
    w = wheel.bit_length()
    c = count.bit_length()
    ratio_floor = w-c
    if count << ratio_floor > wheel:
        ratio_floor -= 1
    assert count << ratio_floor <= wheel < count << (ratio_floor+1)
    length = H-4-w
    # L*count has the given log floor. For the continuous limit use
    # ceil(log2(wheel/count)), which here is strict because wheel is odd.
    assert wheel > count and wheel % 2 == 1
    return w, c, length, length+c-1, H-6-ratio_floor


def physical(primes):
    w = product(primes)
    for original in (True, False):
        q = product([channels(p, original) for p in primes])
        print("original, wheel and rank bits, dyadic length log, dyadic and limit floors",
              original, *cost(w, q))
    assert all(channels(p) <= channels(p, True) for p in primes)


def frontier(primes, limit):
    # At a fixed cost retain only the largest modulus. Among distinct costs
    # drop every ratio already reached at a lower cost.
    states = {1: (1, ())}
    peak = 0
    for p in primes:
        weight = channels(p)
        candidates = states.copy()
        for q, (w, chosen) in states.items():
            price = q*weight
            if price <= limit and candidates.get(price, (0,))[0] < w*p:
                candidates[price] = (w*p, chosen+(p,))
        states = {}
        best_w, best_q = 0, 1
        for q in sorted(candidates):
            w, chosen = candidates[q]
            if w*best_q > best_w*q:
                states[q] = (w, chosen)
                best_w, best_q = w, q
        peak = max(peak, len(states))
    return best_q, best_w, states[best_q][1], peak


def capped(primes):
    limit = 2**74
    smallest = 1
    for i, p in enumerate(primes):
        if smallest*channels(p) > limit:
            break
        smallest *= channels(p)
    assert all(channels(p) <= channels(q) for p, q in zip(primes, primes[1:]))
    # With at most i factors, any later prime can be replaced by an unused
    # earlier prime equal to 1 mod 12 without increasing the price.
    cutoff = [p for p in primes if p % 12 == 1][i-1]
    q, w, chosen, peak = frontier([p for p in primes if p <= cutoff], limit)
    assert prod(channels(p) for p in chosen) == q and prod(chosen) == w
    print("cardinality cap, cutoff, peak, chosen", i, cutoff, peak, chosen)
    print("products, modulus, ratio, costs", q, w, w/q, *cost(w, q))
    hybrid(primes, chosen, w, q)
    for k in (6, 10, 14):
        sample = primes[:k]
        for budget in (32, 2**12, 2**21):
            q, w, _, _ = frontier(sample, budget)
            for size in range(k+1):
                for selection in combinations(sample, size):
                    price = prod(channels(p) for p in selection)
                    assert price > budget or prod(selection)*q <= w*price
    print("exhaustive subsets", 3*sum(2**k for k in (6, 10, 14)))


def hybrid(primes, chosen, wheel, count):
    assert chosen == tuple(p for p in primes if p <= 97)
    inert = [p for p in primes if p > 97 and p % 3 == 2]
    gap = wheel*(len(inert)+1)
    power = gap.bit_length()-1
    assert count*2**60 < 2**(power+5)
    for i, p in enumerate(inert, 1):
        delta = wheel*i*pow(2, H-power, p) % p
        assert p > i and delta
        n = delta
        if p % 4 == 3 and pow(n, (p-1)//2, p) == 1:
            n = p-n
        assert p % 4 == 1 or pow(n, (p-1)//2, p) == p-1
        if p <= 401:
            assert {delta, p-delta} <= forbidden(p, n)
    print("hybrid inert primes, guaranteed gap, power, total log floor",
          len(inert), gap, power, H-power-5+count.bit_length()-1)
    # Match 3 and 5, then use larger inert primes one at a time.
    missing = errors = checks = 0
    for u in (32, 64, 128, 256):
        for pool in ((11,), (11, 17), (11, 17, 23)):
            tests = []
            for i, p in enumerate(pool, 1):
                delta = 15*i*u % p
                n = p-delta if p % 4 == 3 and pow(delta, (p-1)//2, p) == 1 else delta
                tests.append((p, forbidden(p, n)))
            for h in range(1, 15*(len(pool)+1)):
                alive = all(h*u % p not in drops for p, drops in tests)
                assert h % 15 or not alive
                missing += h % 3 == 0 and h*u % 5 in (1, 4) and alive
                errors += h % 15 == 0 and all(h*u % p not in drops for p, drops in tests[:-1])
                checks += 1
    assert errors and missing
    print("hybrid controls, merged channels, dropped final projection", checks, missing, errors)


def binary_rank(rows):
    pivots = {}
    for row in rows:
        while row:
            j = row.bit_length()-1
            if j not in pivots:
                pivots[j] = row
                break
            row ^= pivots[j]
    return len(pivots)


def controls(primes):
    cases = trials = conflicts = wrong = 0
    for p in primes:
        if p > 109:
            break
        residues = [1] if p == 3 else [2] if p == 5 else range(1, p)
        sizes = [len(projected(p, n)) for n in residues]
        assert min(sizes) == channels(p) and sizes[0] == channels(p, True)
        cases += len(sizes)
    for factors in ((3, 5), (5, 7), (3, 5, 7), (5, 11)):
        w = prod(factors)
        sets = {p: projected(p, 2 if p == 5 else 1) for p in factors}
        states = [x for x in range(w) if all(x % p in s for p, s in sets.items())]
        assert len(states) == prod(channels(p, True) for p in factors)
        for step in range(1, w+1):
            order = w//gcd(w, step)
            for length in {1, max(1, order//2), order, order+1}:
                forbidden = {j*step % w for j in range(1, length)}
                if 0 in forbidden:
                    assert length > order
                    conflicts += 1
                    continue
                # Fill all unconstrained entries with ones, then with zeros.
                for free in (False, True):
                    rows = [sum(1 << j for j, y in enumerate(states)
                                if x == y or free and (x-y) % w not in forbidden)
                            for x in states]
                    rank = binary_rank(rows)
                    assert rank*w >= length*len(states)
                    if not free:
                        assert rank == len(states)
                    trials += 1
                if order == w and length == w:
                    # Merging two channels inserts cross terms off the diagonal.
                    bad = [3, 3]+[1 << j for j in range(2, len(states))]
                    assert binary_rank(bad) == len(states)-1
                    wrong += (states[0]-states[1]) % w in forbidden
    assert wrong and conflicts
    print("local cases, rank checks, conflicts, bad merges", cases, trials, conflicts, wrong)


if __name__ == "__main__":
    primes = primes_through(2**20)[1:]
    controls(primes)
    physical(primes)
    capped(primes)

