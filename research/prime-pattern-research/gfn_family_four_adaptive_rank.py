"""Check synthetic adaptive ranking bounds with rationals and exact finite outcomes."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, isqrt, prod
from time import perf_counter, process_time


POOL = 4_093_353
QUOTAS = (1_548_532, 1_564_182)
T = 2**60
D = 2**20
PAIR = 256
UPPER = F(1, 10**6)
EPSILON = F(875, 10**8)
FAILURE = F(5, 10**12)


def root_upper(x):
    """Round a nonnegative square root up at 30 decimal places."""
    scale = 10**30
    y = isqrt(x.numerator*scale**2//x.denominator)
    assert F(y, scale)**2 <= x < F(y+1, scale)**2
    return F(y+1, scale)


def exp_upper(x):
    assert 0 <= x < 1
    return 1/(1-x)


def concentration():
    rho = F(D, T)
    variance = F(D, T-1)/(1-rho)**2
    drift = F(D, 2*(T-1))/(1-rho)
    step = rho/(1-rho)
    deviation = root_upper(84*variance) + 28*step
    assert deviation**2 >= 84*(variance+step*deviation/3)
    assert deviation+drift < EPSILON
    # A partial exponential series bounds the union tail without floating point.
    term = total = F(1)
    for j in range(1, 91):
        term *= F(42, j)
        total += term
    assert 2*POOL/total < FAILURE
    second = exp_upper(F(D, T-1)/(1-F(1, T))**2)-1
    print("Log error in ppm, union tail, likelihood variance",
          float(10**6*(deviation+drift)), float(2*POOL/total), float(second))
    return second


def replacement(multiplier):
    """Expected cost of replacing correlated gates on the simultaneous good event."""
    rho = F(multiplier, T)
    log_ratio = F(PAIR*multiplier**2, T-1)/(1-rho)**2
    survival = UPPER**2*exp_upper(log_ratio)/(1-rho)**2
    return comb(POOL, 2)*survival*F(PAIR+multiplier, T-1)


def ceilings():
    likelihood_var = concentration()
    charged = replacement(D)+replacement(1)
    assert charged < F(8, 10**12)
    print("Both correlation allowances", float(charged))
    for quota in QUOTAS:
        assert 2*quota < POOL
        local = (exp_upper(2*EPSILON)-1)/(1-UPPER)
        print("Quota and good-transcript independent comparison", quota, int(quota*local/(1+local)))
        for lower, upper, excluded in ((F(40, 10**8), F(50, 10**8), 3),
                                        (F(44, 10**8), F(46, 10**8), 2)):
            assert upper*exp_upper(EPSILON) < UPPER
            miss_floor = 1-quota*upper
            assert miss_floor > F(1, 5)
            linear = upper/(1-upper)*root_upper(quota*(POOL-quota)*likelihood_var)
            curvature = POOL*upper**2*likelihood_var/(2*(1-UPPER)**2)
            tail = FAILURE*(quota*lower+POOL*upper/(1-upper))
            budget = linear+curvature+tail+(charged+FAILURE)/miss_floor
            assert (excluded-1)*lower < budget < excluded*lower
            print("Prior endpoints × 10^7, upper test equivalent, excluded count, minimum gap",
                  float(lower*10**7), float(upper*10**7), float(budget/lower), excluded,
                  float(miss_floor*(excluded*lower-budget)))


# Toy gates. Each state is a three-bit mask of struck rows.
ROWS = (1, 2, 4)
PAIRS = tuple(combinations(ROWS, 2))
SUBSETS = range(8)


def gate(t, history):
    special = ROWS[sum(history) % 3]
    padding = (0,)*(t-2)
    yes = (7, special)+padding
    no = tuple(row for row in ROWS if row != special)+padding
    assert Counter(yes+no) == Counter((7, 1, 2, 4)+(0,)*(2*t-4))
    return no, yes


def probabilities(states):
    return {mask: F(sum(x & mask == mask for x in states), len(states))
            for mask in (*ROWS, 3, 5, 6)}


def toy_inputs():
    for t in (4, 5, 6):
        for history in ((), (1,), (1, 1)):
            blocks = gate(t, history)
            prior = probabilities(blocks[0]+blocks[1])
            replies = [probabilities(block) for block in blocks]
            for i in ROWS:
                p = prior[i]
                assert p == F(1, t)
                a, b = (r[i] for r in replies)
                assert (a+b)/2 == p and max(a, b) <= 2*p
                assert (a*a+b*b)/2 <= 2*p*p
            for i, j in PAIRS:
                assert prior[i+j] <= F(3, t*t)
                assert all(r[i+j] <= F(12, t*t) for r in replies)
                assert sum(r[i]*r[j] for r in replies)/2 <= F(2, t*t)


def outcomes(order):
    """Count the surviving rows directly, before three independent fair terminal coins."""
    tables = {bits: Counter() for bits in product(range(2), repeat=3)}
    for events in product(*(range(2*t) for t in order)):
        bits = ()
        live = 7
        for t, event in zip(order, events, strict=True):
            bit, index = divmod(event, t)
            live &= ~gate(t, bits)[bit][index]
            bits += (bit,)
        tables[bits][live] += 1
    assert {counter.total() for counter in tables.values()} == {prod(order)}
    return tables


def pair_allowance(gates, mask):
    """Either version of every other gate may be in force during replacement."""
    allowance = F(0)
    for i, j in PAIRS:
        if mask & (i+j) != i+j:
            continue
        factors = [max(1-g[i]-g[j]+g[i+j], (1-g[i])*(1-g[j])) for g in gates]
        for r, g in enumerate(gates):
            both = F(1, 4)*prod(factors[:r]+factors[r+1:])
            allowance += both*(g[i+j]+g[i]*g[j])
    return allowance


def finite_check():
    toy_inputs()
    positive = dependent = checked = 0
    prior = F(1, 4)
    for order in permutations((4, 5, 6)):
        avg = {mask: F(0) for mask in SUBSETS}
        adaptive = F(0)
        for bits, table in outcomes(order).items():
            gates = [probabilities(gate(t, bits[:i])[bits[i]]) for i, t in enumerate(order)]
            posterior = {i: F(1, 2)*prod(1-g[i] for g in gates) for i in ROWS}
            values = {}
            deviations = {i: posterior[i]-prior for i in ROWS}
            for mask in SUBSETS:
                rows = [i for i in ROWS if mask & i]
                count = len(rows)
                # A success occurs for any nonempty intersection with the terminal mask.
                hits = sum(n for live, n in table.items() for coins in SUBSETS if coins & live & mask)
                actual = F(hits, 8*table.total())
                values[mask] = actual
                avg[mask] += actual/8
                if count == 1:
                    assert actual == posterior[mask]
                independent = 1-prod(1-posterior[i] for i in rows)
                assert abs(actual-independent) <= pair_allowance(gates, mask)
                dependent += actual != independent
                centered = sum(deviations[i] for i in rows) - F(count, 3)*sum(deviations.values())
                assert centered**2 <= F(count*(3-count), 3)*sum(d*d for d in deviations.values())
                linear = sum(deviations[i] for i in rows)/(1-prior)
                curvature = 2*sum(deviations[i]**2 for i in rows)
                for quota in range(count, 4):
                    miss = (1-prior)**quota
                    bound = linear+curvature-(quota-count)*prior
                    assert independent-(1-miss) <= miss*bound
                    checked += 1
            adaptive += max(values[m] for m in (3, 5, 6))/8
        assert all(avg[i] == prior for i in ROWS)
        fixed = max(avg[m] for m in (3, 5, 6))
        positive += adaptive > fixed
        print("Gate order, fixed and adaptive two-row success", order, fixed, adaptive)
    assert positive and dependent
    print("Subset/quota bounds, dependent comparisons, adaptive gains", checked, dependent, positive)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    cpu, wall = process_time(), perf_counter()
    ceilings()
    finite_check()
    print("CPU and elapsed seconds", process_time()-cpu, perf_counter()-wall)
