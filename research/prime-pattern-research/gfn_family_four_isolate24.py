"""Local response trees, singleton isolation charges and weighted posterior prices."""

from fractions import Fraction as F
from itertools import accumulate, product
from math import prod

from flint import arb, ctx


T = 405_946_879_917 << 22
UNIVERSE = 4_093_353
PRIOR = F(454, 10**9)
RISK = F(2, 10**15)
CAPS = (524_928, 1_102_602, 1_587_710, 1_967_886, 2_158_600, 2_242_092, 2_270_713)
STEPS = tuple((2+4*a)*(1 << 21)-4 for a in range(7))
YEAR_MS = 31_557_600_000
FULL = 332_192_639
WIN_MS = 5*FULL+1000*(3*F("32.214769")+F("2916162.38575408310"))
AVAILABLE = (YEAR_MS-WIN_MS)//5


def positive(x, threshold):
    return max(x-threshold, 0)


def local_checks():
    # Bit sets of struck rows, including simultaneous strikes. The rows
    # have the same singleton probability within a gate but not across gates.
    gates = ({0: 5, 1: 2, 2: 2, 4: 2, 8: 2, 3: 1, 12: 1},
             {0: 3, 1: 1, 2: 1, 4: 1, 8: 1, 5: 2, 10: 2})
    coins = [F(1), F(3, 4), F(1, 2), F(1, 4)]
    checks = leaves = isolated = 0

    def potential(fiber, i, threshold):
        bit = 1 << i
        local = []
        cost = F()
        actual = coins[i]
        for g, allowed in zip(gates, fiber, strict=True):
            total = sum(g[x] for x in allowed)
            active = [x for x in allowed if x.bit_count() == 1]
            # Peel only half the available singleton mass on this control.
            x = F(g[bit], 2*total) if bit in allowed else F()
            actual *= F(sum(g[j] for j in allowed if not j & bit), total)
            if active == [bit]:
                local.append(((0, x), (1, 1-x)))
                cost += x
            else:
                assert 2*x <= 1
                local.append(((F(1, 2), 2*x), (1, 1-2*x)))
        value = sum(p*q*positive(coins[i]*u*v, threshold)
                    for (u, p), (v, q) in product(*local))
        assert positive(actual, threshold) <= value
        return value, cost

    def visit(fiber, depth, history, i, threshold):
        nonlocal checks, leaves, isolated
        current, cost = potential(fiber, i, threshold)
        if depth == 4:
            leaves += 1
            isolated += int(cost > 0)
            return current, cost
        j = depth % 2
        # First split on one pair, then revisit once with the other gate's
        # answer deciding whether to split on one product or another pair.
        question = (3, 5)[j] if depth < 2 else (1, 6, 12, 9)[history % 4]
        expected = charged = F()
        total = sum(gates[j][x] for x in fiber[j])
        for answer in (0, 1):
            subset = [x for x in fiber[j] if int(bool(x & question)) == answer]
            if not subset:
                continue
            branch = list(fiber)
            branch[j] = subset
            mass = F(sum(gates[j][x] for x in subset), total)
            updated, new_cost = visit(branch, depth+1, 2*history+answer, i, threshold)
            expected += mass*updated
            charged += mass*new_cost
        assert charged >= cost
        assert expected-current <= threshold*(charged-cost)
        checks += 1
        return current, cost

    for row, threshold in product(range(4), [F(k, 8) for k in range(9)]):
        visit([list(g) for g in gates], 0, 0, row, threshold)
    assert 0 < isolated < leaves
    print("Exact local split inequalities, leaves, leaves with isolation", checks, leaves, isolated)


def failures():
    # Three independent strikes, one on each edge of a triangle. If 0
    # fails, ask which of 1 and 2 was struck on their common edge.
    won = asked = cases = 0
    for a, b, c in product((0, 1), (0, 2), (1, 2)):
        cases += 1
        hits = {a, b, c}
        asked += 0 in hits
        won += 0 not in hits or (3-c) not in hits
    assert (cases, asked, won) == (8, 6, 6)
    assert (2+F(asked, cases))/4 < F(won, cases) == F(2+1, 4)

    # A single nonlocal bit has no identifiable singleton even on slices.
    success = 0
    for i, j in product(range(4), repeat=2):
        def alert(a, b):
            return bool(a and b and a != b)
        signal = alert(i, j)
        for line in ([alert(i, v) for v in range(4)], [alert(v, j) for v in range(4)]):
            assert line.count(signal) >= 2
        chosen = 0 if signal else 1
        success += chosen not in (i, j)
    assert success == 13 and F(success, 16) > F(1, 2)+2*F(1, 8)
    print("Stopped charge and joint signal counterexamples", F(won, cases), F(success, 16))


def interval(f):
    return arb(f.numerator)/f.denominator


def pricing():
    """Bound each stop loss independently of the rational Poisson replay."""
    error = F(256*UNIVERSE+1, T-1)
    length = -interval(PRIOR).log()-interval(error)
    assert length > arb("14.605168638")
    mass = (-2*length).exp()
    probabilities = []
    for j in range(64):
        probabilities.append(mass)
        mass *= 2*length/(j+1)
    cumulative = list(accumulate(probabilities))
    weighted = list(accumulate(q/(1 << j) for j, q in enumerate(probabilities)))
    counts = tuple(c-prev for c, prev in zip(CAPS, (0,)+CAPS[:-1], strict=True))
    cache = {}

    def excess(threshold):
        if threshold not in cache:
            # Terms with 2^{-j} equal to the threshold contribute zero.
            j = threshold.denominator.bit_length()-threshold.numerator.bit_length()
            if threshold*(1 << j) >= 1:
                j -= 1
            assert j < len(cumulative)
            if j < 0:
                assert threshold == 1
                cache[threshold] = arb(0)
            else:
                assert threshold*(1 << j) < 1 <= threshold*(1 << (j+1))
                cache[threshold] = weighted[j]-interval(threshold)*cumulative[j]
        return cache[threshold]

    def report(name, limit, unit):
        print(name, "probability, isolation requirement, threshold",
              limit.str(18), ((arb(1)/2-limit)/interval(unit)).str(18), float(unit))

    def evaluate(n, threshold):
        return interval(n*threshold+RISK)+CAPS[-1]*excess(threshold)

    def weighted_limit(rate, ceiling):
        levels = tuple(min(ceiling, s*rate) for s in STEPS)
        bill = AVAILABLE*rate+levels[-1]
        total = sum(n*excess(t) for n, t in zip(counts, levels, strict=True))
        return interval(bill+RISK)+total

    for n in (8, 17, 1287):
        grid = [F(1, 1 << j) for j in range(28)]
        t = min(grid, key=lambda x: float(evaluate(n, x)))
        report("Constant at "+str(n), evaluate(n, t), t)
        bound = max(grid, key=lambda x: (.5-float(evaluate(n, x)))/float(x))
        report("Isolation at "+str(n), evaluate(n, bound), bound)
        assert evaluate(n, t) < arb(1)/2
    assert (YEAR_MS-WIN_MS)//(STEPS[0]*5)+1 == 1287
    assert (YEAR_MS-WIN_MS)//(FULL*5)+1 == 17
    rates = {F(1, (1 << j)*step) for j, step in product(range(26), STEPS)}
    # The grid search proposes witnesses only. Every displayed inequality
    # is reevaluated with interval arithmetic at an exact rational price.
    rate = min(rates, key=lambda x: float(weighted_limit(x, F(1))))
    base = weighted_limit(rate, F(1))
    assert base < arb(".392523")
    print("Price for minimum bound", rate)
    report("Weighted no isolation", base, min(1, rate*STEPS[-1]))
    candidates = [(a, F(1, 1 << j)) for a in rates for j in range(9, 20)
                  if a*STEPS[0] <= F(1, 1 << j) <= a*STEPS[-1]]
    rate, cap = max(candidates, key=lambda pair:
                    (.5-float(weighted_limit(*pair)))/float(pair[1]))
    price = weighted_limit(rate, cap)
    print("Price and clip for isolation bound", rate, cap)
    report("Weighted isolation", price, cap)
    assert price+1582*interval(cap) < arb(1)/2
    # Extra reject budget before the one-half upper bound could be met.
    lower_steps = AVAILABLE+(arb(1)/2-base)/interval(rate)
    print("Weighted no-isolation verified T4-year floor",
          ((lower_steps*5+interval(WIN_MS))/YEAR_MS).str(18))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    local_checks()
    failures()
    with ctx.workprec(224):
        pricing()
