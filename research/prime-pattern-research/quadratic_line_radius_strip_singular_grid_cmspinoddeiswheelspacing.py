"""Cheap search for a common spacing in the Hasse masks."""

from collections import Counter
from math import lcm, prod

from structure import primes_through


NU = 166_442_935
WIDTH = 1 << 18
PRIMES = [p for p in primes_through(65536) if p % 24 in (17, 23)]
SMALL = primes_through(256)


def order(p):
    n, remaining = p-1, p-1
    for factor in SMALL:
        if factor*factor > remaining:
            break
        if remaining % factor:
            continue
        while remaining % factor == 0:
            remaining //= factor
        while n % factor == 0 and pow(2, n//factor, p) == 1:
            n //= factor
    if remaining > 1 and pow(2, n//remaining, p) == 1:
        n //= remaining
    assert pow(2, n, p) == 1
    return n


def spacings():
    cap = NU//9
    periods = set()
    for base in (55440, 83160, 110880, 360360):
        periods.update(range(base, cap+1, base))
    total = lcm(*range(1, 23))
    values = [1]
    for p in primes_through(22):
        power = p
        old = list(values)
        while total % power == 0:
            values.extend(t*power for t in old if t*power <= cap)
            power *= p
    periods.update(values)
    return sorted(periods)


def fit(g, usable, group):
    for h in range(min(len(usable)//group, (NU-1)//g+1), 9, -1):
        available = [p for p in usable if p > h]
        if len(available) < group*h:
            continue
        budgets = sorted((WIDTH*(1+i*(h-i)), i) for i in range(1, h+1))
        groups = []
        for pos, (threshold, i) in enumerate(reversed(budgets)):
            selected = available[pos*group:(pos+1)*group]
            if prod(selected) <= threshold:
                break
            groups.append((i, selected))
        if len(groups) == h:
            bits = prod(p*p for _, row in groups for p in row).bit_length()
            if (h-1)*g+bits+4 <= NU:
                return h, bits, sorted(groups)
    return 0, 0, []


def census():
    orders = {p: order(p) for p in reversed(PRIMES)}
    runs = []
    for g in spacings():
        usable = [p for p, period in orders.items() if g % period == 0]
        for group in (2, 3):
            height, bits, chosen = fit(g, usable, group)
            runs.append((height, -g, group, bits, len(usable), chosen))
    return runs


def extended():
    # An order common to h>13 groups has to fit at least 13 gaps.
    cap = NU//13
    costs = Counter()
    for p in PRIMES:
        costs[order(p)] += p.bit_length()
    counts = bytearray(cap+1)
    for n, value in costs.items():
        weight = (value+1)//2
        table = bytes(min(255, i+weight) for i in range(256))
        counts[n::n] = counts[n::n].translate(table)

    # Rounding upwards to pairs of bits is used only to remove impossible g.
    height = 14
    threshold = sum((WIDTH*(1+i*(height-i))).bit_length()-1
                    for i in range(1, height+1))
    upper = []
    periods = {p: order(p) for p in reversed(PRIMES)}
    kept = 0
    position = counts.find(bytes([max(counts)]))
    print("Highest rounded period weight", position, counts[position]*2)
    table = bytes(int(2*i >= threshold) for i in range(256))
    flags = counts.translate(table)
    g = flags.find(1)
    while g >= 0:
        kept += 1
        primes = [p for p, n in periods.items() if g % n == 0]
        modulus = prod(primes)
        best = 13
        for h in range(14, min(len(primes)//2, (NU-1)//g+1)+1):
            necessary = prod(WIDTH*(1+i*(h-i)) for i in range(1, h+1))
            if modulus <= necessary:
                break
            best = h
        upper.append((best, g, len(primes), modulus.bit_length(), primes))
        g = flags.find(1, g+1)
    print("Remaining spacings, best possible by product", kept, max(upper)[:4])
    return upper


def mixed(primes, h, reversed_order):
    available = [p for p in primes if p > h]
    thresholds = [(WIDTH*(1+k*(h-k)), k) for k in range(1, h+1)]
    groups = []
    for threshold, k in sorted(thresholds, reverse=reversed_order):
        if not available:
            return []
        group = [available.pop(0)]
        while prod(group) <= threshold:
            if not available:
                return []
            pos = next((i for i in range(len(available)-1, -1, -1)
                        if prod(group)*available[i] > threshold), -1)
            group.append(available.pop(pos))
        groups.append((k, group))
    return sorted(groups)


def best_groups():
    rows = extended()
    for bound, g, _, _, primes in sorted(rows, reverse=True):
        for direction in (False, True):
            groups = mixed(primes, bound, direction)
            if not groups:
                continue
            bits = prod(p*p for _, row in groups for p in row).bit_length()
            if (bound-1)*g+bits+4 <= NU:
                print("Attained height, g, bits", bound, g, bits)
                return g, groups
    raise AssertionError("No admissible grouping")


def run():
    eligible = [p for p in PRIMES if p > 512]
    assert len(eligible) >= 1022
    print("Eligible primes, above 512, H guard for nine bits",
          len(PRIMES), len(eligible), NU-32*1022-9)
    runs = census()
    print("Spacings tested", len(runs)//2)
    for group in (2, 3):
        options = [r for r in runs if r[2] == group]
        print("Best height, negative spacing, group, CRT bits, available",
              max(options)[:-1], Counter(r[0] for r in options).most_common(4))
    best = max(runs)
    print("Chosen", best[:5], best[5][:4], best[5][-4:])


if __name__ == "__main__":
    run()
