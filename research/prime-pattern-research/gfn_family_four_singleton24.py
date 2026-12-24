"""Exact small aggregation controls and outward-rounded Poisson stop-loss bounds."""

from bisect import bisect_left
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, comb, floor, prod


UNIVERSE = 4_093_353
CAP = 2_270_713
T = 405_946_879_917 << 22
B = 256
PRIOR = F(454, 10**9)
RISK = F(2, 10**15)
ERROR = F(B*UNIVERSE+1, T-1)
LOG_FLOOR = F("14.605168638")
YEAR = 31_557_600
FULL = F(332_192_639*5, 1000)
PREFIX = F(4_194_300*5, 1000)
VERIFY = 3*F("32.214769")+F("2916162.38575408310")
SCALE = 10**180


def exp_bracket(x):
    """Bound exp(x) between rational endpoints using a geometric tail."""
    assert 0 < x < 15
    term = total = F(1)
    for j in range(1, 131):
        term *= x/j
        total += term
    tail = term*(x/131)/(1-x/132)
    unit = 10**58
    return F(floor(total*unit), unit), F(ceil((total+tail)*unit), unit)


def ceiling_ratio(a, b):
    return -(-a//b)


class PoissonEnvelope:
    """Enclose the breakpoints of E[(z^N-tau)+] for N of mean r L."""

    def __init__(self, r):
        self.r = r
        self.z = F(r-1, r)
        elo, ehi = exp_bracket(LOG_FLOOR)
        lo = floor(SCALE/ehi**r)
        hi = ceil(SCALE/elo**r)
        assert 0 < lo <= hi
        mass = [lo, hi]
        weighted = [lo, hi]
        self.sums = [(0, 0, 0, 0)]
        self.upper_cdf = []
        # Only the leading part is needed. Check every requested quantile below.
        for j in range(1, 2*ceil(r*LOG_FLOOR)+2):
            pl, ph, wl, wh = self.sums[-1]
            self.sums.append((pl+mass[0], ph+mass[1], wl+weighted[0], wh+weighted[1]))
            self.upper_cdf.append(ph+mass[1])
            for pair, factor in ((mass, r), (weighted, r-1)):
                top = factor*LOG_FLOOR.numerator
                bottom = j*LOG_FLOOR.denominator
                pair[0] = pair[0]*top//bottom
                pair[1] = ceiling_ratio(pair[1]*top, bottom)
        assert self.sums[-1][0]*2 > SCALE
        assert self.sums[-1][1]-self.sums[-1][0] < 10**120

    def interval(self, m, k):
        """Find one common optimal threshold for both exact interval endpoints."""
        assert 1 <= k <= m
        j = bisect_left(self.upper_cdf, ceiling_ratio(k*SCALE, m))
        pl, ph, wl, wh = self.sums[j]
        assert ph*m < k*SCALE <= self.sums[j+1][0]*m
        tau = self.z**j
        low = k*tau+m*(wl-tau*ph)/SCALE
        high = k*tau+m*(wh-tau*pl)/SCALE
        assert 0 < low <= high and high-low < F(1, 10**45)
        return min(F(1), low), min(F(1), high), j

    def first_possible(self, m):
        """First count where this upper envelope stops excluding one half."""
        left, right = 0, m//2
        risk = RISK if m == CAP else 0
        assert self.interval(m, right)[0]+risk >= F(1, 2)
        while left+1 < right:
            mid = (left+right)//2
            _, upper, _ = self.interval(m, mid)
            if upper+risk < F(1, 2):
                left = mid
            else:
                right = mid
        assert self.interval(m, right)[0]+risk >= F(1, 2)
        if left:
            assert self.interval(m, left)[1]+risk < F(1, 2)
        return right


def production():
    assert T == 1_702_664_622_223_392_768
    assert exp_bracket(LOG_FLOOR+ERROR)[1]*PRIOR < 1
    assert exp_bracket(LOG_FLOOR+ERROR+F(1, 10**9))[0]*PRIOR > 1
    paid = (floor((YEAR-VERIFY)/FULL), floor(YEAR/FULL),
            1+floor((YEAR-FULL-VERIFY)/PREFIX), floor(YEAR/PREFIX))
    assert paid == (17, 18, 1287, 1504)
    print("T, log slack and per-year counts", T, float(ERROR), paid)
    for r in (1, 2, 3, 4, 8, 16):
        law = PoissonEnvelope(r)
        for m in (UNIVERSE, CAP):
            risk = RISK if m == CAP else 0
            values, cutoffs = [], []
            for k in paid:
                _, hi, j = law.interval(m, k)
                values.append(min(F(1), hi+risk))
                cutoffs.append(j)
            n = law.first_possible(m)
            if r >= 2:
                assert values[1] < F(1, 10)
            if r >= 3 or (r == 2 and m == CAP):
                assert values[3] < F(1, 2)
            print("r, stock, thresholds, probability ceilings rounded up at 1e-9",
                  r, m, cutoffs, [ceil(v*10**9) for v in values])
            print("Necessary count, full and prefix years rounded down at 1e-5",
                  n, floor((n*FULL+VERIFY)*10**5/YEAR),
                  floor(((n-1)*PREFIX+FULL+VERIFY)*10**5/YEAR))

    # Pairwise-independent products on five distinct coordinates. Keep every
    # integer t from T through Q. Survival telescopes to (T-1)/Q.
    assert comb(81, 5) > CAP
    q = ceil((T-1)/PRIOR)
    p = F(T-1, q)
    assert p <= PRIOR < F(T-1, q-1)
    lower = CAP*p/(1+(CAP-1)*p)
    assert lower > F(1, 2)
    print("Isolated singleton control Q, second-moment lower probability", q, float(lower))


GATES = (5, 7, 11)
PAIRS = (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2)))
COINS = (F(1), F(4, 5), F(2, 3), F(0))


def masks(t):
    """Four dependent affine strikes, each pair independent."""
    counts = Counter()
    for x, y in product(range(t), repeat=2):
        rows = (x, y-1, x+y, x+2*y-2)
        mask = sum(1 << i for i, v in enumerate(rows) if v % t == 0)
        counts[mask] += 1
    for i in range(4):
        assert sum(w for mask, w in counts.items() if mask >> i & 1) == t
        assert counts[1 << i] >= t-3
        for j in range(i):
            assert sum(w for mask, w in counts.items() if mask >> i & mask >> j & 1) == 1
    return counts


def reply(mask, r, grouping, use_or):
    groups = PAIRS[grouping] if r == 2 else (range(4),)
    counts = tuple(sum(mask >> i & 1 for i in group) for group in groups)
    return tuple(int(v > 0) for v in counts) if use_or else counts


def run_policy(first, r, use_or, strikes):
    order = list(GATES)
    order.remove(first)
    order.insert(0, first)
    history = []
    grouping = 0
    for step in range(3):
        t = order[step]
        answer = reply(strikes[t], r, grouping, use_or)
        history.append((t, grouping, answer))
        if step == 0 and sum(answer) % 2:
            order[1], order[2] = order[2], order[1]
        grouping = (grouping+answer[0]+step+1) % 3
    return tuple(history)


def rebates(r):
    """Independent peeled multipliers before the Poisson relaxation."""
    out = Counter({F(1): F(1)})
    for t in GATES:
        chance = F(r*(t-3), t*t)
        nxt = Counter()
        for value, probability in out.items():
            nxt[value] += probability*(1-chance)
            nxt[value*F(r-1, r)] += probability*chance
        out = nxt
    assert sum(out.values()) == 1
    return out


def stop_loss(law, threshold):
    return sum(probability*max(0, x-threshold) for x, probability in law.items())


def finite():
    tables = {t: masks(t) for t in GATES}
    weight = prod(t*t for t in GATES)
    slates = list(combinations(range(4), 2))
    payoff = {(mask, slate): 1-prod(1-COINS[i] for i in slate if not (mask >> i) & 1)
              for mask in range(16) for slate in slates}
    outputs = set()
    checks = transcripts = 0
    for first, r, use_or in product(GATES, (2, 4), (False, True)):
        tree = defaultdict(Counter)
        fixed = Counter()
        for values in product(*(tables[t] for t in GATES)):
            strikes = dict(zip(GATES, values, strict=True))
            path = run_policy(first, r, use_or, strikes)
            count = prod(tables[t][mask] for t, mask in strikes.items())
            union = values[0] | values[1] | values[2]
            tree[path][union] += count
            fixed[union] += count
        assert sum(fixed.values()) == weight
        assert len({path[1][0] for path in tree}) == 2
        laws = [Counter() for _ in COINS]
        best = F()
        for path, outcomes in tree.items():
            transcripts += 1
            total = sum(outcomes.values())
            reconstructed = list(COINS)
            for t, group, answer in path:
                matching = {mask: w for mask, w in tables[t].items()
                            if reply(mask, r, group, use_or) == answer}
                for i in range(4):
                    alive = sum(w for mask, w in matching.items() if not mask >> i & 1)
                    reconstructed[i] *= F(alive, sum(matching.values()))
            for i in range(4):
                alive = sum(w for mask, w in outcomes.items() if not mask >> i & 1)
                posterior = COINS[i]*F(alive, total)
                assert posterior == reconstructed[i]
                laws[i][posterior] += F(total, weight)
            best += max(sum(w*payoff[mask, s] for mask, w in outcomes.items()) for s in slates)
        fixed_best = max(sum(w*payoff[mask, s] for mask, w in fixed.items()) for s in slates)
        assert best >= fixed_best
        outputs.add((fixed_best/weight, best/weight))
        bound = rebates(r)
        for coin, law in zip(COINS, laws, strict=True):
            assert sum(law.values()) == 1
            comparison = Counter()
            for value, mass in bound.items():
                comparison[coin*value] += mass
            for cut in set(law) | set(comparison):
                assert stop_loss(law, cut) <= stop_loss(comparison, cut)
                checks += 1
    assert any(a < b for a, b in outputs)
    print("Policies, transcripts, stop-loss controls, best fixed and adaptive chances",
          12, transcripts, checks, max(a for a, _ in outputs), max(b for _, b in outputs))

    # Two pair partitions together can name the struck row.
    fresh = [tuple(reply(1 << i, 2, group, True) for group in (0, 1)) for i in range(4)]
    assert len(set(fresh)) == 4
    for group in (0, 1):
        assert set(Counter(y[group] for y in fresh).values()) == {2}
    print("Two-way classes per separate reply, joint singletons", len(set(fresh)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    finite()
    production()
