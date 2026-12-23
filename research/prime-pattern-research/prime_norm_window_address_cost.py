"""Exact period and incidence costs of singleton addresses on guarded quartets."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product


def batches(bits, rounds, weighted=True):
    """Minimize the incidence charge with exactly this many terminal rounds."""
    width = min(15, bits)
    weights = (1,)*width+((2, 4)[:bits-width] if weighted else (1,)*(bits-width))

    @cache
    def optimal(start, left):
        if left == 1:
            return sum(weights[start:]) << (16-start), (bits-start,)
        trials = []
        for stop in range(start+1, bits-left+2):
            rest, schedule = optimal(stop, left-1)
            here = sum(weights[start:stop]) << (16-start)
            trials.append((here+rest, (stop-start,)+schedule))
        return min(trials)

    return optimal(0, rounds)


def all_compositions(bits):
    """Independently score all placements of cuts among the ordered code bits."""
    best = {}
    costs = [1]*min(bits, 15)+[2, 4][:max(0, bits-15)]
    for cuts in range(1 << (bits-1)):
        start = total = 0
        for j, rate in enumerate(costs):
            total += rate << (16-start)
            if cuts >> j & 1:
                start = j+1
        rounds = cuts.bit_count()+1
        best[rounds] = min(total, best.get(rounds, total))
    for rounds, value in best.items():
        assert value == batches(bits, rounds)[0]


def calendar():
    primary = 1+332192807*Q("0.0066899224")+110890419*Q(".002")
    replay = primary+110890419*Q(".001")
    allowance = Q("290.25")*86400-224*4700-7340032*Q(".0010003")-replay
    print("proof and replay", float(primary), float(replay))
    assert allowance < 9*(primary+1)
    prefix = 55*131072
    for drop in range(4):
        k = 1 << drop
        bits = 17-drop
        assert ((1 << bits)*k == 131072)
        assert (1 << (bits+5))*k == 2**22
        all_compositions(bits)
        available = allowance-k*(primary+1)
        assert available > 0
        periods = 6+min(bits, 15)+sum((2, 4)[:max(0, bits-15)])
        print("attempts", k, "answers", bits+6, "budget", float(available),
              "equal", float(available/(bits+6)), "periods", periods,
              "unit", float(available/periods))
        for rounds in (1, 2, 3, 4, bits):
            base, _ = batches(bits, rounds, False)
            charge, plan = batches(bits, rounds)
            print("rounds", rounds, "unweighted", base, "weighted", charge,
                  "batch", plan if rounds < bits else "single",
                  "unit", float(available/(prefix+charge)))
    first, second = allowance-(primary+1), allowance-2*(primary+1)
    assert first/27 < second/23 and first/23 > second/22
    print("period gain", float(second*27/(first*23)),
          "last unit break-even", float((primary+1)/4),
          "fixed ratio", float((4*first-27*(primary+1))/(23*(primary+1)-first)))
    print("single vs double drop",
          float((primary+1)/(4*65536)), float((primary+1)/4))


def period_of(mask, ranks):
    for d in (1, 2, 4):
        if all(((i, u) in mask) == ((i, (u+d) % 4) in mask)
               for i, u in product(range(ranks), range(4))):
            return d


def arbitrary_splits():
    """Exact minimax over balanced adaptive splits of an eight-slot terminal."""
    stats = Counter()
    full = frozenset(product(range(2), range(4)))

    @cache
    def solve(cell, k):
        if len(cell) == k:
            return 0
        best = 1000
        for subset in combinations(cell, len(cell)//2):
            left = frozenset(subset)
            right = cell-left
            # A mask may extend outside a live cell to realize a smaller period.
            cost = min(d*len({(i, t % d) for i, t in left})*(4//d)
                       for d in (1, 2, 4)
                       if not {(i, t % d) for i, t in left} & {(i, t % d) for i, t in right})
            best = min(best, cost+max(solve(left, k), solve(right, k)))
            stats["splits"] += 1
        return best

    for k, expected in ((1, 12), (2, 8), (4, 4)):
        assert solve(full, k) == expected
        stats["minimax"] += 1
        for size in range(9):
            capacity = 4
            if size != 4:
                assert max(size, 8-size) > capacity
                stats["unbalanced"] += 1
    print("splits", dict(stats))


def pascal_rows(size):
    rows = [1]
    for _ in range(1, size):
        rows.append(rows[-1] ^ (rows[-1] << 1))
    return rows


def hasse_checks():
    stats = Counter()
    ranks, period, a = 8, 256, 4
    rows = pascal_rows(4*period)
    all_slots = list(product(range(ranks), range(4)))
    for odd in (3, 5, 7):
        inverse = pow(odd, -1, 4*period)
        stride = odd*a
        assert stride*(ranks-1) < period
        positions = {(i*stride+d*period): (i, d) for i, d in all_slots}
        weights = [a*4, a*2, a, period, period*2]
        for previous in range(5):
            for fixed in range(1 << previous):
                anchor = sum(weights[j] for j in range(previous) if fixed >> j & 1)
                for j in range(previous, 5):
                    scale = (1, 1, 1, 2, 4)[j]
                    size = period*scale
                    free = sum(weights[h] for h in range(previous, 5)
                               if h != j and weights[h] < size)
                    order = size-1-free
                    selected = set()
                    for i, d in all_slots:
                        tag = i*a+(inverse*d % 4)*period
                        if tag & sum(weights[:previous]) == anchor and not tag & weights[j]:
                            selected.add((i, d))
                    assert len(selected) == 16 >> previous
                    assert period_of(selected, ranks) == scale
                    for delta in range(4*period):
                        entry = positions.get(delta)
                        r = (inverse*delta-anchor) % size
                        got = rows[size-1-r] >> order & 1
                        assert got == (entry in selected)
                        wrong = rows[size-1-inverse*delta % size] >> order & 1
                        stats["missing anchor"] += wrong != got
                        stats["residues"] += 1
                        if entry:
                            i, d = entry
                            wrong_tag = i*a+d*period
                            naive = (wrong_tag & sum(weights[:previous]) == anchor
                                     and not wrong_tag & weights[j])
                            stats["wrong translate"] += naive != got
                    stats["queries"] += 1
    assert stats["missing anchor"] and stats["wrong translate"]
    print("Hasse", dict(stats))

def descend(active, plan, width):
    live = list(range(1 << width))
    remaining = width
    for size in plan:
        remaining -= size
        cell = 0
        for j in range(remaining, remaining+size):
            reply = sum(1 for i in live if active >> i & 1 and not i >> j & 1) % 2
            cell |= (1-reply) << (j-remaining)
        live = [i for i in live if i >> remaining & ((1 << size)-1) == cell]
    return live


def reply_checks():
    stats = Counter()
    for k, bits in ((1, 3), (2, 2), (4, 1)):
        for cuts in range(1 << (bits-1)):
            ends = [0]+[j+1 for j in range(bits-1) if cuts >> j & 1]+[bits]
            plan = tuple(b-a for a, b in zip(ends, ends[1:]))
            for active in range(1 << 8):
                result = descend(active, plan, 3)
                assert len(result) == k
                hit = any(active >> r & 1 for r in result)
                if active.bit_count() == 1:
                    assert hit
                    stats["singletons"] += 1
                if active.bit_count() % 2:
                    if len(plan) == bits:
                        assert hit
                        stats["odd descent"] += 1
                    else:
                        stats["missed XOR"] += not hit
                if active == 1 << 7:
                    assert 7 in result
                    stats["zero code"] += 1
    assert stats["missed XOR"]
    print("terminal", dict(stats))


def irregular():
    # Change in (11) above 2^22 names, using the largest possible list for the pair error.
    s = Q(".017569")
    p = s/131072
    k = Q("7.13")
    z = 32*s-56*Q("12.052")*s**2/42
    b = Q(".023652391")+s*(k-3*Q(".06389553")*(k-1))/3
    origin = Q(".494187258608")+2*(1540-880)*s/(3*2**21)
    assert 56*56*s*55**2 < 2**19
    assert b < 2*z/3 and 1+b > 2*56*s/3

    def bound(extra):
        step = p*extra
        return origin+step*(1+b-2*z/3)-step*step/3

    for target in (Q(".5"), Q(".502002")):
        old, new = 0, 24*131072
        assert bound(old) < target < bound(new)
        while new-old > 1:
            middle = (old+new)//2
            if bound(middle) < target:
                old = middle
            else:
                new = middle
        print("irregular", float(target), "last below", 2**22+old,
              "extra", old, float(bound(old)), float(bound(new)),
              "second probability", float(target-Q(".494187258608")))

    # A public draw chooses one of two trees, then a hidden location chooses a leaf.
    # Several leaves have a second name, but only one primary ever fails.
    reads = offered = won = first_wins = 0
    for public in (0, 1):
        tree = [(j, 4+j%2) if j <= public+1 else (j,) for j in range(4)]
        offered += sum(len(names)-1 for names in tree)
        assert sum(map(len, tree))-len(set().union(*tree)) == public
        for hidden in range(32):
            leaf = 0 if hidden == 31 and public else hidden % 4
            names = tree[leaf]
            winner = names[-1] if hidden == 31 and public else names[0]
            first_wins += winner == names[0]
            reads += winner != names[0]
            won += winner in names
    assert won-first_wins == reads == 1 and offered == 5
    assert Q(reads, 64) != Q(offered, 8)
    print("irregular control", offered, reads, won)


if __name__ == "__main__":
    calendar()
    arbitrary_splits()
    hasse_checks()
    reply_checks()
    irregular()
