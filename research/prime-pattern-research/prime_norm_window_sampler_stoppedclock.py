"""Two concurrent proof deadlines using an independent dominating cost process."""

from fractions import Fraction as F
from itertools import product
from math import prod

from flint import arb, ctx

from prime_norm_prefix import LOSS
from prime_norm_window_sampler_laddercost import calendar, constants, errors
from prime_norm_window_sampler_log import DEBIT
from prime_norm_window_sampler_moretime import COUNT, WIDTH, prices
from prime_norm_window_sampler_rails import shift_bound
from prime_norm_window_sampler_stages import ball


def residual(mean, second, cap):
    """Exact first two moments of the universal dominating tail."""
    assert 0 < mean < second/mean < cap
    first = mean*(2+(second/mean**2).log())-second/cap
    square = 2*second*(1+(cap*mean/second).log())-mean**2
    assert mean < first < cap and first**2 < square
    return first, square


def deadline(cash, marks, costs, empty):
    """Bound the exponential transform of the affordable segment count."""
    mu, variance, c, first, square = costs
    q = (cash-marks*(c+first))/mu-1
    assert q > 0
    lam = -empty.log()
    f = (-lam*q).exp()
    coefficient = (1-(1+lam*q)*f)/q**2
    minimum = f-(lam*f)**2/(4*coefficient)
    assert coefficient > 0 and minimum > 0
    limit = int((-minimum.log()/lam).ceil().unique_fmpz())
    assert 0 < limit <= COUNT and empty**limit <= minimum
    sigma2 = (limit*variance+marks*(square-first**2))/mu**2
    transform = f+coefficient*sigma2
    expected = q+2+arb.pi()*sigma2.sqrt()/2
    if expected > limit:
        expected = arb(limit)
    assert 0 < transform < 1
    return limit, transform, expected, q


def project(level, slope, table, lam, verbose=False):
    (a, b, _), data, _, wrap = prices(level, slope, table)
    c, mean, variance, other, other2 = data
    first, square = residual(other, other2, WIDTH*c)
    per = mean+WIDTH*arb(".031")+arb("1.25")
    costs = per, variance, c, first, square
    empty = 1-a-b
    t1, t2 = calendar(1, 0, 1), calendar(2, 0, 1)
    early = deadline(t2, 1, costs, empty)
    retry = deadline(t1, 2, costs, empty)
    initial = deadline(t1, 1, costs, empty)
    assert initial[0] >= max(early[0], retry[0])
    primary = a*(1-initial[1])/(1-empty)
    backup = a*b*(1-early[1]-(1-empty)*early[2]*retry[1]/empty)/(1-empty)**2
    assert backup > 0
    states = 2*(1+int(t1.floor().unique_fmpz()))
    movement = (COUNT-1)*(states*lam/4+4*arb(2)**-128)
    net = primary+backup-movement-WIDTH*COUNT*wrap-ball(LOSS+DEBIT)
    if verbose:
        print("per segment, variance, mark charge, envelope mean and second",
              *map(float, costs))
        for name, values in (("early", early), ("retry", retry), ("first", initial)):
            print(name, "limit, exponential, count, center", *map(float, values))
        print("primary, retry, movement, wraps", *map(float, (
            primary, backup, movement, WIDTH*COUNT*wrap)))
    print("level, slope, net", level, slope, float(net))
    return net


def toy_credit():
    """Compare all ordered symbol words with the truncated geometric bound."""
    n = 5
    empty, a, b = F(1, 2), F(1, 5), F(3, 10)
    weights = (b, empty, a)  # false, empty, prime, in increasing order
    words = list(product(range(3), repeat=n))
    checked = changes = reversed_limits = 0
    for early, retry in product(range(n+1), repeat=2):
        def wins(word):
            hits = [(i, x) for i, x in enumerate(word, 1) if x != 1]
            if not hits:
                return False
            if hits[0][1] == 2:
                return True
            return (len(hits) >= 2 and hits[0][0] <= early and hits[1][0] <= retry
                    and hits[1][1] == 2)
        truth = F(0)
        for word in words:
            won = wins(word)
            truth += won*prod(weights[x] for x in word)
            checked += 1
            for i, x in enumerate(word):
                if x < 2:
                    better = word[:i]+(x+1,)+word[i+1:]
                    assert won <= wins(better)
                    changes += 1
        bound = a*(1-empty**n)/(1-empty)
        bound += a*b*(1-empty**early-(1-empty)*early*empty**(retry-1))/(1-empty)**2
        assert bound <= truth
        if early <= retry:
            assert bound == truth
        else:
            reversed_limits += bound < truth
    assert reversed_limits
    print("weighted cases, monotone changes, strict reversed caps", checked, changes, reversed_limits)


def toy_stop():
    """Direct non-identical increments with common mean and a random initial shift."""
    pairs = ((1, 7), (2, 6), (0, 8), (3, 5), (1, 7), (2, 6))
    lam = arb(2).log()
    count = valid = failed = 0
    for cash in range(10, 38):
        q = arb(cash-3)/4-1
        f = (-lam*q).exp()
        coefficient = (1-(1+lam*q)*f)/q**2
        sufficient = arb(2)**(-len(pairs)) < f-(lam*f)**2/(4*coefficient)
        mean = second = stopped = 0
        for initial, *steps in product((0, 6), *pairs):
            spent = initial
            for j, step in enumerate(steps, 1):
                spent += step
                if spent > cash:
                    break
            deviation = spent-4*j-3
            mean += deviation
            second += deviation**2
            stopped += 9+sum((4-x)**2 for x, _ in pairs[:j])
            affordable = j-int(spent > cash)
            z = arb(deviation)/4
            quadratic = f+lam*f*z+coefficient*z**2
            if sufficient:
                assert arb(2)**(-affordable) <= quadratic
                valid += 1
            else:
                failed += int(arb(2)**(-affordable) > quadratic)
            count += 1
        assert mean == 0 and second == stopped
    assert valid and failed
    print("stopped paths, quadratic checks, failures dropping the cap test", count, valid, failed)


if __name__ == "__main__":
    toy_credit()
    with ctx.workprec(192):
        toy_stop()
        constants()
        table, lam = errors(), shift_bound()
        assert project(70_000_000, 2000, table, lam, True) > arb(".5")
        assert project(70_000_000, 2002, table, lam) > arb(".5")
        assert project(70_000_000, 2003, table, lam) < arb(".5")
