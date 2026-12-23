"""Irregular writes and changing partitions along the shared Lucas chain."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, prod

from flint import ctx, fmpz

from grid_parallel_regroup import plan, shortest
from grid_proth_mix import bands, independent, labels
from product import trace


M = 332_192_807
PRIOR = 20_581_832 + 10_871_945
FULL = 20_581_832 + 10_521_988
SAMPLE = 4_309_361
YEAR_BITS = 8*320_000_000_000*31_557_600


def bound(n, lag, fan=1, cap=None, omitted=0, degree_rate=0):
    """Conservative bit lower bound, including the two free bits per vertex."""
    span = M - 3
    limit = (M*(cap or n)).bit_length()-1
    usable = n*(span-limit) - (limit+lag)*omitted
    cost = Fraction(M*usable, (limit+lag)*fan*((1 << lag)+1))
    return cost - 2*n*(span+1) - M*degree_rate*span


def report():
    for n in (FULL, PRIOR, SAMPLE):
        discarded = n*(n.bit_length()-1)
        for lag in (1, 2, 4, 6, 7, 8, 9, 10):
            base = bound(n, lag)
            nested = bound(n, lag, omitted=discarded)
            fan = int((base + 2*n*(M-2))/(YEAR_BITS + 2*n*(M-2)))
            if fan:
                assert bound(n, lag, fan=fan) > YEAR_BITS
            assert bound(n, lag, fan=fan+1) <= YEAR_BITS
            max_degree = (nested - YEAR_BITS)//(M*(M-3))
            print(n, lag, "years, nested years, fan, total degree per update",
                  round(float(base/YEAR_BITS), 6), round(float(nested/YEAR_BITS), 6),
                  fan, max_degree)
    for cap in (1, 8, 12, 13, 16, 1024):
        print("Ten-update gap, cap, years", cap, float(bound(FULL, 10, cap=cap)/YEAR_BITS))
    for n, lag in ((FULL, 1), (FULL, 9), (SAMPLE, 6)):
        limit = (n*M).bit_length()-1
        delta = (bound(n, lag)-YEAR_BITS)*((1 << lag)+1)/M/n
        print(n, lag, "discarded links per label or missing fraction",
              float(delta), float(delta*(limit+lag)/(M-3)))


def selected(m):
    wheel = prod(p for p in range(3, 98) if fmpz(p).is_prime())
    result = []
    for row in bands(5):
        count = 0
        for n, d, sign in labels(m, row):
            if gcd(n, wheel) == 1:
                result.append((n, d, sign))
                wheel *= n
                count += 1
                if count == 3:
                    break
    assert len(result) == 6
    return result


def partition(charges, splits):
    totals = [0]
    choice = [0]
    for parts in splits[1:]:
        cost, part = min((charges[p]+totals[rest], p) for p, rest in parts)
        totals.append(cost)
        choice.append(part)
    return totals, choice


def frames(m, entries):
    moduli = [n for n, d, sign in entries]
    products, _, splits = plan(moduli)
    h = products[-1]
    current = -2*pow(3, -1, h) % h
    costs, optimal, choices, fractions = [], [], [], []
    for _ in range(m-2):
        states = [None]
        heights = [0]
        for modulus in products[1:]:
            p, q = shortest(current % modulus, modulus)
            assert gcd(q, modulus) == 1 and (p-current*q) % modulus == 0
            assert p not in (0, q, -q, 2*q, -2*q)
            states.append((p, q))
            heights.append(max(abs(p), q).bit_length())
        totals, choice = partition(heights, splits)
        costs.append(heights)
        optimal.append(totals)
        choices.append(choice)
        fractions.append(states)
        current = (current*current - 2) % h
    for n, d, sign in entries:
        prime = bool(fmpz(n).is_prime())
        assert (trace(current % n, d, n) == 0) == prime == independent(m, n, d, sign)
    return costs, optimal, choices, fractions, splits


def best_times(charges, lag):
    total = [charges[0]]
    for i, charge in enumerate(charges[1:], 1):
        total.append(charge + min(total[max(0, i-lag):i]))
    return total[-1]


def transitions(size, lag):
    """Predecessors for each vector of times since the last stored label."""
    states = list(product(range(lag), repeat=size))
    index = {state: i for i, state in enumerate(states)}
    incoming = []
    for state in states:
        saved = sum(1 << i for i, age in enumerate(state) if age == 0)
        possible = [range(lag) if age == 0 else (age-1,) for age in state]
        incoming.append((saved, [index[prev] for prev in product(*possible)]))
    return incoming


def asynchronous(optimal, incoming):
    # Every incoming edge at a vertex stores the same subset.
    full = len(optimal[0])-1
    total = [optimal[0][full]] + [10**18]*(len(incoming)-1)
    parents = []
    for frame in optimal[1:]:
        row = [min(prev, key=total.__getitem__) for _, prev in incoming]
        total = [total[parent]+frame[mask] for parent, (mask, _) in zip(row, incoming)]
        parents.append(row)
    state = 0
    history = []
    for row in reversed(parents):
        history.append(incoming[state][0])
        state = row[state]
    assert state == 0
    return total[0], [full]+history[::-1]


def check_brute(optimal, lag):
    # Three labels over six updates, including every optional write pattern.
    paths = []
    for pattern in range(1 << 5):
        visits = [0]+[j+1 for j in range(5) if pattern >> j & 1]+[6]
        if max(b-a for a, b in zip(visits, visits[1:])) <= lag:
            paths.append([j in visits for j in range(7)])
    small = [row[:8] for row in optimal[:7]]
    brute = min(sum(row[a+2*b+4*c] for row, a, b, c in zip(small, *triple))
                for triple in product(paths, repeat=3))
    assert brute == asynchronous(small, transitions(3, lag))[0]


def check_path(m, entries, choices, fractions, history, lag, cost):
    latest = [None]*len(entries)
    links = Counter()
    heights = {}
    first = len(fractions)-len(history)
    for time, mask in enumerate(history, first):
        while mask:
            part = choices[time][mask]
            node = (time, part)
            p, q = fractions[time][part]
            heights[node] = max(abs(p), q).bit_length()
            for i, (n, d, sign) in enumerate(entries):
                if part >> i & 1:
                    expected = trace(-2*pow(3, -1, n) % n, 1 << time, n)
                    assert (p - expected*q) % n == 0
                    if time > first:
                        links[latest[i], node] += 1
                    latest[i] = node
            mask ^= part
    assert all(t == m-3 for t, part in latest) and sum(heights.values()) == cost
    incoming, outgoing = Counter(), Counter()
    exact = charged = 0
    limit = (m*len(entries)).bit_length()-1
    for (left, right), size in links.items():
        incoming[right] += 1
        outgoing[left] += 1
        gap = right[0]-left[0]
        assert 1 <= gap <= lag
        x = Fraction(*fractions[left[0]][left[1]])
        for _ in range(gap):
            x = x*x - 2
        y = Fraction(*fractions[right[0]][right[1]])
        exact += x == y
        payload = (1 << gap)*(heights[left]+2) + heights[right]+2
        if payload >= size*m:
            charged += size*(limit+gap)
        else:
            assert x == y
    assert charged >= len(entries)*(m-3-first-limit)
    fan = max(max(incoming.values()), max(outgoing.values()))
    assert m*charged <= (limit+lag)*fan*((1 << lag)+1)*(cost+2*len(heights))
    return len(links), exact, fan


def compare(costs, optimal, splits, lag, graph):
    last = len(costs)-1
    fixed, sync_stride = [], []
    for phase in range(1, lag+1):
        times = [0]+list(range(phase, last, lag))+[last]
        charges = [sum(col) for col in zip(*(costs[t] for t in times))]
        fixed.append(partition(charges, splits)[0][-1])
        sync_stride.append(sum(optimal[t][-1] for t in times))
    by_group = [best_times(column, lag) for column in zip(*costs)]
    flexible = partition(by_group, splits)[0][-1]
    sync = best_times([row[-1] for row in optimal], lag)
    free, history = asynchronous(optimal, graph)
    assert free <= flexible <= min(fixed)
    assert free <= sync <= min(sync_stride) <= min(fixed)
    return [min(fixed), flexible, min(sync_stride), sync, free], history


def trials():
    graphs = {lag: transitions(6, lag) for lag in (2, 3)}
    totals = {(lag, start): [0]*5 for lag in graphs for start in (0, 9)}
    links = exact = peak = 0
    for m in (17, 23, 31, 43, 61, 83):
        entries = selected(m)
        costs, optimal, choices, fractions, splits = frames(m, entries)
        for lag, graph in graphs.items():
            if m == 17:
                check_brute(optimal, lag)
            for start in (0, 9):
                result, history = compare(costs[start:], optimal[start:], splits, lag, graph)
                count, same, fan = check_path(m, entries, choices, fractions, history, lag, result[-1])
                links += count
                exact += same
                peak = max(peak, fan)
                prior = totals[lag, start]
                totals[lag, start] = [a+b for a, b in zip(prior, result)]
    for key, result in totals.items():
        print("Lag and first retained stage", key, "total bits", result)
    print("Transitions, exact over the rationals, maximum fan", links, exact, peak)
    assert (links, exact, peak) == (1881, 28, 5)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    ctx.threads = 1
    report()
    trials()
