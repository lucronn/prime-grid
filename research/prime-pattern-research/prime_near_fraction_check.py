"""Independent check of the fractional calendar using launch indices and log products."""

from dataclasses import dataclass
from decimal import Decimal as D, getcontext
from math import ceil, exp, expm1, fsum, log, log1p


getcontext().prec = 36
SIZE = 2**26
VARIANCE = SIZE + 1.62e-10 * SIZE**2
FIRST_FINAL = 64 * (66 - 43)


@dataclass(frozen=True)
class Publication:
    ready: D
    cutoff: int
    natural_log: float
    mean_floor: float


def calendar():
    """Telescope the cumulative count upper bounds, resetting at price changes."""
    time = 2_201_000 + D(SIZE) / 1000
    previous = charged = 0
    stages = []
    for power in range(43, 68):
        for part in range(27 if power == 67 else 64):
            cutoff = (64 + part) << (power - 6)
            t = D(cutoff).ln()
            if cutoff <= 2**64:
                price = D("1.13027344e-6")
                radius = D(".01") if cutoff < 2**50 else D(".00081")
                time += (cutoff - previous) * D("5e-9")
            else:
                price = D("1.52431641e-6") if cutoff <= 2**66 else D("1.52529297e-6")
                radius = D(".000214")
                time += 3600 + (cutoff - previous) * D("1e-8")
            scale = D(cutoff) / (2 * t)
            center = scale * (1 + (1 + (2 + 6 / t) / t) / t)
            upper = center + scale * radius
            time += 60 + 6 * SIZE * D("5e-8") + (upper - charged) * price
            charged = center - scale * radius if cutoff in (2**64, 2**66) else upper
            previous = cutoff
            # The mean affects the variance and shortage terms only.
            s = 43 * log(2)
            u = log(cutoff)
            error = 12 * 2.072 / (8192 * 26 * log(2)) + 2 / (SIZE - 2)
            error += (1/s - 1/u + 1.5/s**2 + .5/u**2) / (40 if cutoff <= 2**64 else 210)
            census = 265801708855961769 / 2**61
            mean = SIZE * (census * 26 * log(2) / u * (1 - error) - 3e-18)
            assert not stages or stages[-1].ready < time
            stages.append(Publication(time, cutoff, u, mean))
    assert len(stages) == FIRST_FINAL + 91 and stages[FIRST_FINAL].cutoff == 2**66
    return stages


def success(final, groups, total, deep):
    """Evaluate the mean-product bound directly, with no power-sum approximation."""
    t = final.natural_log
    p = 1.781072417990198 * (t / log(2)) / 332192808
    log_miss = log1p(-p)
    terms, slopes, widths = [], [], []
    for stage, count in groups:
        s = stage.natural_log
        error = (1/s - 1/t + 1.5/s**2 + .5/t**2) / 210 + 2 / (stage.cutoff - 2)
        chance = p * (s/t * (1 - error) - 2e-16)
        assert 0 < chance < p
        terms.append(count * log1p(-chance))
        slopes.append(count / (stage.mean_floor**2 * (1 - chance)))
        widths.append(count / stage.mean_floor)
    log_failure = deep * log_miss + fsum(terms) + log1p(p * VARIANCE * fsum(slopes))
    remainder = exp(deep * log_miss) * 2 * VARIANCE * (p * fsum(widths))**2
    gap = final.mean_floor - total
    assert gap > 0
    shortage = min(-expm1(total * log_miss) * VARIANCE / (VARIANCE + gap**2),
                   p * VARIANCE / (4 * gap))
    return -expm1(log_failure) - remainder - shortage - .002002 - total / 2**128


def decimal_winner(stages, first, index, total):
    """Recheck the winning sign by multiplying the individual Decimal factors."""
    ln2 = D(2).ln()
    variance = SIZE + D("1.62e-10") * SIZE**2
    t = D(stages[index].cutoff).ln()
    p = D("1.78107241799019798523650410310717955") * t / (ln2 * 332192808)
    census = D(265801708855961769) / 2**61
    base_error = 12 * D("2.072") / (8192 * 26 * ln2) + D(2) / (SIZE - 2)

    def error(a, b):
        return (1/a - 1/b) + 3/(2*a*a) + 1/(2*b*b)

    def mean(s, cutoff):
        loss = base_error + error(43 * ln2, s) / (40 if cutoff <= 2**64 else 210)
        return SIZE * (26 * census * ln2 / s * (1 - loss) - D("3e-18"))

    product = corrected = D(1)
    scale = D(0)
    for j in range(index):
        count = first[j + 1] - first[j]
        if count == 0:
            continue
        cutoff = stages[j].cutoff
        s = D(cutoff).ln()
        low = mean(s, cutoff)
        ratio = s/t * (1 - error(s, t)/210 - D(2)/(cutoff - 2)) - D("2e-16")
        factor = 1 - p * ratio
        block = factor**count
        corrected = block * (corrected + product * count * p * variance / (low**2 * factor))
        product *= block
        scale += 2 * count * p / low
    gap = mean(t, stages[index].cutoff) - total
    short = min(p * variance / (4 * gap), (1 - (1-p)**total) * variance / (gap**2 + variance))
    miss = (1-p)**(total - first[index]) * (corrected + variance * scale**2 / 2)
    return 1 - miss - short - D(".002002") - D(total) / 2**128


def check(stages, ms, day, expected):
    unit = D(ms) / 1000
    squares = 332198947 * D(".0066899224")
    step = squares + 332200996 * unit + 1
    deadline = (day - 75) * 86400 - squares - 332211232 * unit - 1
    # Place the first launch at the remaining slack after all whole steps.
    total, slack = divmod(deadline - stages[0].ready, step)
    total = int(total)
    start = stages[0].ready + slack
    assert 0 < total <= 2_200_000 and start + total * step == deadline
    first = []
    for stage in stages:
        k = min(total, ceil((stage.ready - start) / step))
        assert 0 <= k <= total
        assert k == total or start + k * step >= stage.ready
        assert k == 0 or start + (k - 1) * step < stage.ready
        first.append(k)
    first.append(total)

    groups, scores = [], {}
    for index, stage in enumerate(stages):
        if first[index] == total:
            break
        if index >= FIRST_FINAL:
            deep = total - first[index]
            scores[index - FIRST_FINAL] = success(stage, groups, total, deep)
        count = first[index + 1] - first[index]
        if count:
            groups.append((stage, count))
    assert sum(count for _, count in groups) == total
    best, runner = sorted(scores, key=scores.get, reverse=True)[:2]
    print("ms, day, feasible, primaries, deep, best, runner-up, lead",
          ms, day, len(scores), total, total - first[FIRST_FINAL + best],
          best, runner, f"{scores[best] - scores[runner]:.12g}")
    for candidate in range(best - 1, best + 2):
        if candidate in scores:
            print(candidate, f"{scores[candidate]:.15f}")
        else:
            lag = stages[FIRST_FINAL + candidate].ready - (deadline - step)
            assert lag > 0
            print(candidate, "past last start by seconds", round(lag, 3))
    assert best == expected
    precise = decimal_winner(stages, first, FIRST_FINAL + best, total)
    assert abs(precise - D(scores[best])) < D("1e-15")
    print("Decimal margin", precise - D(".5"))
    return precise


if __name__ == "__main__":
    publications = calendar()
    for linear_ms, crossing, addition in ((0, 50781390, 73), (1, 58210631, 84)):
        before = check(publications, linear_ms, crossing - 1, addition)
        after = check(publications, linear_ms, crossing, addition)
        assert before < .5 <= after
