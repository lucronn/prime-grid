"""Conditional probability tables, extremal witnesses and mean probe prices."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import ceil, comb


RHO = (1-F(1, 2**27))*F(".87")/(2**23) - F(1, 2**100)
LIMIT = F("1.6e-6")
ERROR = F(".00641966")


def parameters(n, rho, limit):
    a = 1 - (n-1)*limit/2
    b = 1 - (n-2)*limit/4
    pairs = comb(n, 2)*rho**2
    return a, b, n*rho-pairs, pairs


def work(n, rho, limit, error):
    a, b, h, pairs = parameters(n, rho, limit)
    if (n+1)*limit <= 1:
        return (a*max(0, h-error) + (b-a)*max(0, pairs-error))/limit
    return max(0, h-error-limit)*(1+2*limit)/(2*limit)


def first_hit(n, rho, limit, target):
    assert n*limit <= 1
    a = 1 - (n-1)*limit/2
    return (a*target + (1-a)*max(0, target-n*rho*(1-rho)))/limit


def conditional_tables(n, denominator, cap):
    """Sorted multiset of nonempty supports. Fill unused mass with zeros."""
    full = (1 << n)-1
    counts = [0]*n

    def extend(row, start):
        yield row + (0,)*(denominator-len(row))
        if len(row) == denominator:
            return
        available = sum(1 << i for i, count in enumerate(counts) if count < cap)
        for mask in range(start, full+1):
            if mask & ~available:
                continue
            for i in range(n):
                counts[i] += mask >> i & 1
            yield from extend(row+(mask,), mask)
            for i in range(n):
                counts[i] -= mask >> i & 1

    yield from extend((), 1)


def conditional_check(n, denominator, cap):
    # The fifth tag is the sum of the first four in the cyclotomic basis.
    size = 1 << n
    words = [mask if mask < 16 else mask ^ 31 for mask in range(size)]
    low_weight = [words[mask] for mask in range(size) if mask.bit_count() <= 2]
    assert len(set(low_weight)) == len(low_weight)
    assert all(words[mask] for mask in range(1, size) if mask.bit_count() <= 4)
    # Scale the two small-cap inequalities by 4 times the denominator.
    a = 4*denominator - 2*(n-1)*cap
    b = 4*denominator - (n-2)*cap
    tables = comparisons = guesses = 0
    for row in conditional_tables(n, denominator, cap):
        tables += 1
        mass = sum(mask.bit_count() for mask in row)
        pairs = sum(comb(mask.bit_count(), 2) for mask in row)
        no_hit = [0]*size
        cost = [0]*size
        for subset in range(size):
            remaining = Counter(words[mask] for mask in row if not mask & subset)
            no_hit[subset] = sum(remaining.values())
            if subset:
                previous = [subset ^ (1 << i) for i in range(n) if subset >> i & 1]
                cost[subset] = min(cost[j]+no_hit[j] for j in previous)
            best = max(remaining.values(), default=0)
            guesses += best > remaining[0]
            errors = no_hit[subset] - best
            reads = cost[subset]
            hits = denominator-no_hit[subset]
            assert (denominator+cap)*hits <= 2*cap*reads
            assert (mass-pairs-errors-cap)*(denominator+2*cap) <= 2*cap*reads
            if (n+1)*cap <= denominator:
                assert a*(mass-pairs-errors) <= 4*cap*reads
                assert a*mass - (2*a-b)*pairs <= 4*cap*reads + b*errors
                all_hit = row.count(size-1) if subset else 0
                assert a*hits + (4*denominator-a)*all_hit <= 4*cap*reads
            comparisons += 1
    print("width, denominator, max count, laws, subsets, better nonzero guess",
          n, denominator, cap, tables, comparisons, guesses)
    return guesses


def matchings(vertices):
    if not vertices:
        yield ()
        return
    first = vertices[0]
    for i in range(1, len(vertices)):
        rest = vertices[1:i] + vertices[i+1:]
        for matching in matchings(rest):
            yield ((1 << first) | (1 << vertices[i]),) + matching


def add_type(law, masks, weight, limit):
    assert len(masks)*limit <= 1
    assert sum(masks) == (1 << sum(mask.bit_count() for mask in masks))-1
    law[0] += weight*(1-len(masks)*limit)
    cost = (1-len(masks)*limit)*len(masks)
    for steps, mask in enumerate(masks, 1):
        law[mask] += weight*limit
        cost += steps*limit
    return weight*cost


def check_moments(law, n, rho):
    assert sum(law.values()) == 1 and min(law.values()) >= 0
    for i in range(n):
        assert sum(p for mask, p in law.items() if mask >> i & 1) == rho
    for i, j in combinations(range(n), 2):
        both = (1 << i) | (1 << j)
        assert sum(p for mask, p in law.items() if mask & both == both) == rho**2


def witnesses(n, rho, limit):
    one = tuple(1 << i for i in range(n))
    all_matchings = list(matchings(tuple(range(n))))
    law = Counter({0: 1-rho/limit})
    single = n*rho*(1-(n-1)*rho)
    pair = comb(n, 2)*rho**2
    one_cost = add_type(law, one, single/(n*limit), limit)
    mass = pair/((n//2)*limit*len(all_matchings))
    pair_cost = sum(add_type(law, matching, mass, limit) for matching in all_matchings)
    check_moments(law, n, rho)
    for error in (0, pair/2, pair, pair+single/2, pair+single):
        served_pairs = max(0, 1-error/pair)
        served_singles = 1-max(0, error-pair)/single
        cost = served_pairs*pair_cost + served_singles*one_cost
        assert cost == work(n, rho, limit, error)

    law = Counter({0: 1-rho/limit})
    single = n*rho*(1-rho)
    one_cost = add_type(law, one, single/(n*limit), limit)
    full_cost = add_type(law, ((1 << n)-1,), rho**2/limit, limit)
    check_moments(law, n, rho)
    for target in (0, single/2, single, single+rho**2/2, single+rho**2):
        cost = min(1, target/single)*one_cost + max(0, target-single)*full_cost/rho**2
        assert cost == first_hit(n, rho, limit, target)
    return len(all_matchings)


def production():
    for limit in (RHO, LIMIT):
        total = 0
        for bits in (16, 18, 20, 21, 22):
            n = 1 << bits
            zero = work(n, RHO, limit, F(0))
            small = work(n, RHO, limit, ERROR)
            print("n, cap, reads at zero/allowed error, allowed fraction", n,
                  float(limit), f"{float(zero):.6f}", f"{float(small):.6f}",
                  f"{float(small/n):.9f}")
            if bits >= 20:
                total += small
            if (n+1)*limit > 1:
                _, _, h, pair = parameters(n, RHO, limit)
                count = int(1/limit)
                assert count*limit == 1 and 0 < h < 1
                needed = count + ceil(count*pair/h)
                assert needed <= n and pair <= h
                for error, lower in ((0, zero), (ERROR, small)):
                    witness = (h-error)*(F(count+1, 2)-limit)
                    assert 0 <= witness-lower < F(".500002")
                print("max grouping width, allowed-error gap", needed, float(witness-small))
        seconds = F(18_381_627)/total
        print("three-word mean reads, affordable s/read", float(total), float(seconds))


if __name__ == "__main__":
    conditional_check(4, 10, 2)
    conditional_check(5, 6, 1)
    assert conditional_check(4, 5, 2) > 0
    for width in (4, 6, 8):
        for ratio in (2, 4):
            count = witnesses(width, F(1, 4*width), F(1, ratio*width))
            print("witness width, cap denominator, matchings", width, ratio*width, count)
    production()
