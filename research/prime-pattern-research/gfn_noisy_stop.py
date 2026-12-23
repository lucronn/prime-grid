"""Finite stopping policies and an adaptive converse for a noisy GFN indicator."""

from dataclasses import dataclass
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import product
from math import comb

from flint import arb, ctx

from gfn_pooled_bits import YEAR
from gfn_single_tag import HEIGHT, INVENTORY, LOSS, TARGET, nominal, proof_prices


HORIZON = 640
UPPER = 1 << 44
DRAWS = 1 << 32
SCALE = 1 << 64
ALLOWANCE = "0.000002"


def ball(value):
    return arb(value.numerator)/value.denominator


def likelihood(n, bad, rate):
    """The prime returns a one with probability rate/10, the null with 1/2."""
    return Fraction(rate**bad*(10-rate)**(n-bad), 5**n)


@dataclass(frozen=True)
class Profile:
    recall: Fraction
    false_alarm: Fraction
    mean: Fraction
    second: Fraction


def nominate(candidates, probe, rate, threshold, strict_draws, budget, rng,
             horizon=HORIZON, upper=UPPER):
    """Spend at most budget probes and nominate at most one row for verification."""
    calls = 0
    for candidate in candidates:
        strict = rng.randrange(DRAWS) < strict_draws
        numerator = denominator = 1
        for step in range(horizon):
            if calls == budget:
                return None, calls
            answer = probe(candidate, step)
            if answer not in (0, 1):
                raise ValueError("expected a binary response")
            numerator *= rate if answer else 10-rate
            denominator *= 5
            calls += 1
            if numerator >= upper*denominator:
                return candidate, calls
            margin = numerator*threshold.denominator - denominator*threshold.numerator
            if margin < 0 or (margin == 0 and not strict):
                break
    return None, calls


def profile(rate, threshold, horizon=HORIZON, upper=UPPER):
    """Count words by their first terminal prefix, extending them to the horizon."""
    active = {0: 1}
    hits = alarms = cost = second = final = mass = 0
    for n in range(1, horizon+1):
        next_words = {}
        for bad, count in active.items():
            for j in (bad, bad+1):
                next_words[j] = next_words.get(j, 0)+count
        active = {}
        divisor = 5**n
        for bad, count in next_words.items():
            weight = rate**bad*(10-rate)**(n-bad)
            hit = weight >= upper*divisor
            if not hit and n < horizon and weight*threshold.denominator > divisor*threshold.numerator:
                active[bad] = count
                continue
            null = count << (horizon-n)
            prime = count*weight*10**(horizon-n)
            final += null
            mass += prime
            cost += n*null
            second += n*n*null
            if hit:
                alarms += null
                hits += prime
        if not active:
            break
    assert final == 1 << horizon and mass == 10**horizon and alarms*upper <= final
    return Profile(Fraction(hits, mass), Fraction(alarms, final),
                   Fraction(cost, final), Fraction(second, final))


def breakpoints(rate):
    """All likelihood values in the lower-boundary interval, sorted exactly."""
    points = {}
    low, high = Fraction(1, 200), Fraction(1, 2)
    bad = 0
    for n in range(1, HORIZON+1):
        while bad <= n and likelihood(n, bad, rate) > high:
            bad += 1
        j = bad
        while j <= n:
            x = likelihood(n, j, rate)
            if x < low:
                break
            points[x] = (n, j)
            j += 1
    return sorted({low, high, *points}), points


def mixture(rate, grid, required):
    values, positions = grid
    left, right = 0, len(values)-1
    while right-left > 1:
        mid = (left+right)//2
        recall = ball(profile(rate, values[mid]).recall)
        if recall > required:
            left = mid
        else:
            assert recall < required
            right = mid
    costly = profile(rate, values[left])
    cheap = profile(rate, values[right])
    assert ball(cheap.recall) < required < ball(costly.recall)
    assert cheap.mean < costly.mean
    portion = (required-ball(cheap.recall))/ball(costly.recall-cheap.recall)
    draw = int((DRAWS*portion).ceil().unique_fmpz())
    assert 0 < draw <= DRAWS
    w = Fraction(draw, DRAWS)
    plan = Profile(cheap.recall*(1-w)+costly.recall*w,
                   cheap.false_alarm*(1-w)+costly.false_alarm*w,
                   cheap.mean*(1-w)+costly.mean*w,
                   cheap.second*(1-w)+costly.second*w)
    assert ball(plan.recall) >= required
    penalty = (costly.recall-cheap.recall)/(costly.mean-cheap.mean)
    print("Threshold (n, ones), draw below for strict cutoff, lambda",
          positions[values[right]], draw, ball(penalty).str(13))
    assert values[right] == likelihood(*positions[values[right]], rate)
    return plan, int(SCALE*penalty)


def potential(rate, penalty, depth=HORIZON):
    """Round down after the fair transition. The stop obstacle is the local LR."""
    prev = [0]*(depth+1)
    ones = [rate**j for j in range(depth+1)]
    zeros = [(10-rate)**j for j in range(depth+1)]
    for n in reversed(range(depth)):
        den = 5**n
        current = []
        for j in range(n+1):
            stop = ones[j]*zeros[n-j]*SCALE//den
            probe = penalty+(prev[j]+prev[j+1])//2
            current.append(min(stop, probe))
        prev = current
    assert 0 < prev[0] <= depth*penalty
    return Fraction(prev[0], SCALE)


def lower(rate, p, target, penalty):
    """Universal query lower bound at the required discovery probability."""
    q = 1-p
    n = INVENTORY
    lam = arb(penalty)/SCALE
    cap = HORIZON*lam
    eta = (1+p*cap/q).log()/cap
    slack = (1-target).log()-n*q.log()
    start = ball(potential(rate, penalty))
    exact = (n*start-cap-slack/eta)/lam
    info = -(arb(rate*(10-rate))/25).log()/2
    average = q/p*((slack/(n-1)).exp()-1)
    entropy = (-(n-1)*average.log()-arb(n).log())/info
    assert exact > entropy > 0
    return tuple(int(x.ceil().unique_fmpz()) for x in (entropy, exact))


def price(p, plan, target, prices, required):
    q = 1-p
    mean = ball(plan.mean)
    v = ball(plan.second)+p*HORIZON**2-(q*mean)**2
    z = arb(16)
    expected = INVENTORY*(mean+p*HORIZON)
    reserve = (2*INVENTORY*v*z).sqrt()+2*HORIZON*z/3
    budget = int((expected+reserve).ceil().unique_fmpz())
    # Never need more than M independent virtual walks, one per candidate.
    initial = 1-(1-p*ball(plan.recall))**INVENTORY
    bad = INVENTORY*ball(plan.false_alarm)+(-z).exp()
    assert bad < arb(ALLOWANCE) and initial-bad > target
    assert initial-bad-arb(str(LOSS)) > arb(".500088407582")
    assert required <= budget
    print("Recall, false alarm, mean and second moment on composites",
          *(ball(v).str(13) for v in (plan.recall, plan.false_alarm, plan.mean, plan.second)))
    print("Gross lower, total cap, gap %", (initial-bad).str(15), budget, round(100*(budget/required-1), 6))
    for _, _, subtotal in prices:
        print("Sufficient and necessary s/reply, one and ten T4-years",
              *(round((years*YEAR-subtotal)/calls, 9)
                for years in (1, 10) for calls in (budget, required)))
    # Sensitivity only. Charge the full earlier screen and fixed allocation
    # even though the predictor works directly from the measured 44-bit list.
    common = Decimal("1953.681937")+Decimal("119.125625")
    reference = Decimal("112353.622917")
    fixed = prices[-1][2]+common*YEAR
    print("All-in s/reply at 2x, 10x historical with full common charges",
          *(round((reference*YEAR/factor-fixed)/budget, 6) for factor in (2, 10)))
    return budget


def fixed_success(p, rate, rows, probes):
    """Integrate the largest posterior by the minimum observed count of ones."""
    q = 1-p
    tail = arb(1)
    chance = arb(0)
    for j in range(probes+1):
        null_mass = arb(comb(probes, j))/(1 << probes)
        prime = p*ball(likelihood(probes, j, rate))
        mass = (q+prime)*null_mass
        remaining = tail-mass
        chance += (tail**rows-remaining**rows)*prime/(q+prime)
        tail = remaining
    assert tail.contains(0)
    return chance


def clip_bounds(p, rate, target):
    """Price arbitrary fixed allocations using a common cap per observation path."""
    q = 1-p
    initial = -q.log()
    clips = [arb(v)/100 for v in (1, 2, 4, 8, 16)]
    # Each unexamined count decreases the expected log by at most its initial value.
    drops = [initial/257 for _ in clips]
    for n in range(1, 257):
        weights = [arb(0) for _ in clips]
        for j in range(n+1):
            charge = (1+p*ball(likelihood(n, j, rate))/q).log()
            paths = comb(n, j)
            for i, clip in enumerate(clips):
                assert charge < clip or charge > clip
                weights[i] += paths*min(clip, charge)
        for i, weight in enumerate(weights):
            decrease = (initial-weight/(1 << n))/n
            if decrease > drops[i]:
                drops[i] = decrease
            else:
                assert decrease < drops[i]
    return [int(((-(1-target).log()-c)/r).ceil().unique_fmpz())
            for c, r in zip(clips, drops, strict=True)]


def fixed_prices(p, rate, target, budget, subtotal):
    low, high = 0, 256
    while high-low > 1:
        mid = (low+high)//2
        if fixed_success(p, rate, INVENTORY, mid) > target:
            high = mid
        else:
            low = mid
    before = fixed_success(p, rate, INVENTORY, low)
    after = fixed_success(p, rate, INVENTORY, high)
    assert before < target < after
    floors = clip_bounds(p, rate, target)
    best = max(floors)
    assert budget <= best <= INVENTORY*high
    print("Equal probes/row, gross below, gross there, total", high,
          before.str(14), after.str(14), INVENTORY*high)
    print("Fixed lower caps, query ratio, saved %", floors, round(best/budget, 6),
          round(100*(1-budget/best), 6))
    print("With slower proof at 1s/reply, T4-years, fixed >=, sequential <=, ratio >=",
          *(round(value, 7) for value in ((best+subtotal)/YEAR, (budget+subtotal)/YEAR,
                                          (best+subtotal)/(budget+subtotal))))


def persistent_limit(p, target):
    """Grant perfect separation of prime-like tapes from ordinary composites."""
    def hit(tick):
        mass = p+(1-p)*tick/10**15
        return p*(1-(1-mass)**INVENTORY)/mass

    lo, hi = 0, 10**9
    while hi-lo > 1:
        mid = (lo+hi)//2
        if hit(mid) >= target:
            lo = mid
        else:
            hi = mid
    assert hit(lo) > target > hit(hi)
    count = (arb(".05").log()/(1-arb(lo)/10**15).log()).ceil().unique_fmpz()
    print("Impostor probability in 1e-15, independent clean rows needed at 95%", lo, hi, count)


def fixed_controls():
    """Independently sum optimal selection over every two-row reply word."""
    checks = 0
    p = Fraction(1, 8)
    for rate, probes in product((1, 2), range(6)):
        success = Fraction(0)
        for x, y in product(range(1 << probes), repeat=2):
            first, other = sorted((x.bit_count(), y.bit_count()))
            chosen = p*likelihood(probes, first, rate)
            background = 1-p+p*likelihood(probes, other, rate)
            success += chosen*background/(1 << (2*probes))
            checks += 1
        assert fixed_success(ball(p), rate, 2, probes).contains(ball(success))
    print("Fixed oracle checks", checks)


def controls():
    from random import Random

    rng = Random(20261221)
    checks = 0
    for rate, horizon, cutoff in product((1, 2), range(1, 9), (Fraction(1, 9), Fraction(1, 3))):
        expected = profile(rate, cutoff, horizon, 4)
        alarms = hits = steps = second = 0
        for path in product((0, 1), repeat=horizon):
            lr = Fraction(1)
            for n, answer in enumerate(path, 1):
                lr *= Fraction(rate if answer else 10-rate, 5)
                if lr <= cutoff or lr >= 4:
                    break
            steps += n
            second += n*n
            if lr >= 4:
                alarms += 1
                hits += rate**sum(path)*(10-rate)**(horizon-sum(path))
            selected, calls = nominate([0], lambda row, j: path[j], rate, cutoff, 0,
                                       horizon, rng, horizon, 4)
            assert calls == n and (selected == 0) == (lr >= 4)
            checks += 1
        words = 1 << horizon
        assert expected == Profile(Fraction(hits, 10**horizon), Fraction(alarms, words),
                                   Fraction(steps, words), Fraction(second, words))
    print("One-row path checks", checks)
    # Exact hit at the lower threshold. Both branches must respect exhaustion.
    def reply(row, step):
        return int(row == 0 and step == 0)

    for draw, winner, calls in ((0, 1, 4), (DRAWS, 0, 7)):
        args = ([0, 1], reply, 1, Fraction(1, 5), draw)
        assert nominate(*args, calls, rng, 10, 4) == (winner, calls)
        assert nominate(*args, calls-1, rng, 10, 4) == (None, calls-1)

    # Depth three, two rows. At every node choose either query and at the
    # leaves choose a nominee. Sum exact miss likelihoods on the fair tree.
    for rate in (1, 2):
        penalty = SCALE//16
        cost = Fraction(penalty, SCALE)
        depth = 3
        start = potential(rate, penalty, depth)
        p = Fraction(1, 8)
        q = 1-p
        cap = depth*cost
        eta = (1+ball(p*cap/q)).log()/ball(cap)
        bound = ball(q**2)*(eta*ball(2*start-cap-depth*cost)).exp()

        def trees(lrs, remaining):
            if not remaining:
                return [q*(q+p*x) for x in lrs]
            results = []
            for row in (0, 1):
                children = []
                for mult in (rate, 10-rate):
                    pair = list(lrs)
                    pair[row] *= Fraction(mult, 5)
                    children.append(trees(pair, remaining-1))
                results.extend((l+r)/2 for l, r in product(*children))
            return results

        misses = trees([1, 1], depth)
        assert len(misses) == 32768 and ball(min(misses)) >= bound
        print("Rate, adaptive trees, smallest miss, bound", rate, len(misses),
              min(misses), bound.str(12))


def study():
    prices = list(proof_prices())
    target = arb(str(TARGET))
    for rate in (1, 2):
        grid = breakpoints(rate)
        for density in (100, 99):
            print("Adverse prime reply %, density %", 10*rate, density)
            p = nominal(HEIGHT, 44)*density/100
            if rate == 1:
                persistent_limit(p, target)
            required = (1-(1-target-arb(ALLOWANCE))**(arb(1)/INVENTORY))/p
            plan, penalty = mixture(rate, grid, required)
            entropy, bellman = lower(rate, p, target, penalty)
            print("Entropy and Bellman lower bounds", entropy, bellman)
            budget = price(p, plan, target, prices, bellman)
            fixed_prices(p, rate, target, budget, prices[-1][2])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable verification assertions")
    with ctx.workprec(192), localcontext() as context:
        context.prec = 60
        controls()
        fixed_controls()
        study()
