"""Reprice higher-frequency publication on the TF50 and TF66 calendars."""

from dataclasses import dataclass
from decimal import Decimal as D
from functools import cache

from prime_near_depth import EGAMMA, HEIGHT, LN2, SIZE, YEAR, supply, test_seconds
from prime_near_pipeline import EARLIEST, LAUNCH_CAP, RESERVE_SECONDS, schedule


@dataclass(frozen=True)
class Prefix:
    lower_count: D
    upper_count: D
    lower_survival: D
    upper_survival: D


def theta_error(s, t, divisor):
    return (1/s-1/t+3/(2*s*s)+1/(2*t*t))/divisor


@cache
def prefix(cutoff):
    """Complete-period product enclosure and count bounds at any checkpoint."""
    assert 2**43 <= cutoff and cutoff**2 <= 2**135
    log_b = D(cutoff).ln()
    wide = cutoff > 2**64
    if wide:
        count_error = D(".000214")
        theta, interior, initial = 210, D(".0015"), D(".000003")
    elif cutoff >= 2**50:
        count_error = D(".00081")
        theta, interior, initial = 40, D(".0015"), D(".000003")
    else:
        count_error = D(".01")
        theta, interior, initial = 40, D(".005"), D(".00005")
    assert (1/(theta*log_b)+interior/(log_b-4)+24/(log_b**4*(1-10/log_b))
            +initial < count_error)
    scale = 1+1/log_b+2/log_b**2+6/log_b**3
    active = cutoff/(2*log_b)
    error = 12*D("2.072")/(8192*26*LN2)+theta_error(43*LN2, log_b, theta)
    error += D(2)/(2**26-2)
    limit = D(".000235") if cutoff <= 2**66 else D(".000236")
    assert error < (limit if wide else D(".0005"))
    census = D(265801708855961769)/2**61
    low = census*26*LN2/log_b*(1-error)
    high = (census+D(1978665)/2**61)*26*LN2/log_b/(1-error)
    assert low > D("2.995")*LN2/log_b
    if cutoff <= 2**66 and cutoff & (cutoff-1) == 0:
        check = supply(cutoff.bit_length()-1)
        assert abs(active*(scale+count_error)-check[3]) < D("1e-28")
        assert abs(low-check[4])+abs(high-check[5]) < D("1e-45")
    return Prefix(active*(scale-count_error), active*(scale+count_error),
                  low-D("3e-18"), high+D("3e-18"))


def checkpoints(parts, depth):
    size, launches, rate = ((SIZE, LAUNCH_CAP, D("1.03027344")) if depth == 66
                            else (2**20, 16, D(".57958984")))
    stage = 60+6*size*D("5e-8")
    ready, limits = {}, {}
    boundary = EARLIEST+(64-EARLIEST)*parts
    for j in range((depth-EARLIEST)*parts+1):
        power, rem = divmod(j, parts)
        cutoff = 2**(EARLIEST+power)*(parts+rem)//parts
        assert cutoff % 2**23 == 0
        counts = prefix(cutoff)
        # The existing backward scheduler numbers consecutive releases from 43.
        index = EARLIEST+j
        if index <= boundary:
            time = (1000+launches+D(size)/1000+(j+1)*stage+cutoff*D("5e-9")
                    +counts.upper_count*(rate*D("1e-6")+D("1e-7")))
        else:
            additional = counts.upper_count-prefix(2**64).lower_count
            time = (ready[boundary]+(index-boundary)*(3600+stage)
                    +(cutoff-2**64)*D("1e-8")+additional*D("1.52431641e-6"))
        assert index == EARLIEST or time > ready[index-1]
        ready[index], limits[index] = time, cutoff
    assert len(limits)*176 <= 256*2**10
    return size, launches, ready, limits


def rates(depth, cutoffs, cancel, *, final=None):
    if final is None:
        final = 2**depth
    end = prefix(final)
    out = {}
    for index, cutoff in cutoffs.items():
        if cutoff >= final:
            continue
        current = prefix(cutoff)
        ratio = end.lower_survival/current.upper_survival
        if cancel:
            s, t = D(cutoff).ln(), depth*LN2
            error = theta_error(s, t, 210)+D(2)/(cutoff-2)
            direct = s/t*(1-error)-D("2e-16")
            assert ratio <= direct <= 1
            ratio = direct
        out[index] = ratio, current.lower_survival
    return out


def probability(depth, size, rates_by_index, slots, last, *, final=None, density=None):
    """Product inequality and independent secant, each with its own shortfall."""
    total, late = sum(slots.values()), slots.get(last, 0)
    p = EGAMMA*depth/HEIGHT if density is None else density
    if final is None:
        final = 2**depth
    variance = size+D("1.62e-10")*size**2
    gap = size*prefix(final).lower_survival-total
    assert gap > 0 and 0 < late < total
    main = D(1)
    slope = curvature = missed = D(0)
    for index, count in slots.items():
        if index == last:
            continue
        ratio, low = rates_by_index[index]
        minimum = size*low
        factor = 1-p*ratio
        main *= factor**count
        slope += count*p*variance/(minimum**2*factor)
        curvature += 2*count/minimum
        missed += count*(1-ratio+variance/minimum**2)
    fail_all, fail_late = (1-p)**total, (1-p)**late
    bad = variance/(gap**2+variance)
    shortfall = min((1-fail_all)*bad, p*variance/(4*gap))
    debit = total*D(2)**-128+(D(".002002") if depth >= 66 else 0)
    product = 1-fail_late*(main*(1+slope)+variance*(p*curvature)**2/2)-shortfall
    secant = (1-bad)*(1-fail_all)-(fail_late-fail_all)*missed/(total-late)
    return product-debit, secant-debit


def replay(parts, depth, cancel, brackets):
    size, launches, ready, cutoffs = checkpoints(parts, depth)
    last = max(ready)
    conditional = rates(depth, cutoffs, cancel)
    if depth == 66:
        print("parts, cancellation, screen years", parts, cancel, round(ready[last]/YEAR, 6))
    for linear_ms, (crossing, secant_day) in enumerate(brackets):
        primary, replay_price = test_seconds(D(linear_ms)/1000)
        step = primary+1

        def check(day):
            budget = day*86400-RESERVE_SECONDS-replay_price-1
            count = int((budget-ready[EARLIEST])//step)
            assert 0 < count <= launches
            slots = schedule(ready, last, step, budget, count)
            # For every occupied block verify both the first and last launch.
            later = 0
            for index in sorted(slots, reverse=True):
                end = budget-(later+1)*step
                later += slots[index]
                assert ready[index] <= budget-later*step
                assert index == last or end < ready[index+1]
            assert later == count
            score, alternative = probability(depth, size, conditional, slots, last)
            return score, alternative, count, slots[last]

        if depth == 50:
            score, alternate, count, late = check(365)
            assert 0 < alternate <= score < D(".000003")
            print("annual", parts, cancel, linear_ms, count, late,
                  round(100*score, 12), round(100*alternate, 12))
            continue

        # Brackets from a separate floating-point search. Only replay neighbors.
        for position, day in enumerate((crossing, secant_day)):
            before = check(day-1)[position]
            result = check(day)
            assert before < D(".5") <= result[position]
            print("long", linear_ms, ("product", "secant")[position], day,
                  round(day/D("365.25"), 5), *result[2:],
                  round(before, 12), round(result[position], 12))


if __name__ == "__main__":
    cases = (
        (16, False, ((51103584, 51173658), (58678706, 58739950))),
        (16, True, ((51093123, 51161599), (58668239, 58728112))),
        (64, False, ((51095964, 51164887), (58671098, 58731335))),
        (64, True, ((51085560, 51152901), (58660699, 58719567))),
    )
    for subdivisions, cancelled, days in cases:
        replay(subdivisions, 66, cancelled, days)
        replay(subdivisions, 50, cancelled, days)
