"""Price rolling sieve snapshots, with conservative moments for early publication."""

from dataclasses import dataclass
from decimal import Decimal as D, getcontext
from math import ceil, exp, fsum, log, log1p

from prime_near_fraction_check import SIZE, calendar, success


getcontext().prec = 40
TICKS = 10**10
DAY = 86400 * TICKS
YEAR = 365.25 * DAY
LN2 = D(2).ln()
GAMMA_EXP = D(".577215664901532860606512090082402431").exp()
VAR = SIZE + D("1.62e-10") * SIZE**2
PRICES = tuple(map(D, ("1.13027344e-6", "1.52431641e-6", "1.52529297e-6")))
PUBLISH = 60 + 6 * SIZE * D("5e-8")


def component_checks():
    # Each row is (maximum log2 base, segment bits, minimum band bits,
    # upper base count, bounds on direct, queued and emission rates).
    for base, bits, band, count, direct, queue, emit in (
        (28, 20, 37, 2**28, 2.52, .40, .17),
        (32, 20, 50, 244_000_000, 2.52, .475, .124),
        (33.75, 16, 54, 657_140_754, 2.40, .76, .12),
    ):
        s, t = bits * log(2), base * log(2)
        low = 1.781 * (s - .5/s)
        high = 1.782 * (t + .5/t)
        positions = 2**(band - 2)
        records = 82024 if bits == 20 else 6542
        assert log(1.782 * (s + .5/s) / 2) + 2 * records / positions < direct
        assert log(high / low) + 2 * count / positions < queue
        assert 4 / ((band - 3) * log(2)) < emit
        fixed = 3 + 5 * emit + 1.5 * direct + (8 * records + 10000) / 2**bits
        price = 25 if bits == 20 else 40
        assert fixed + price * queue < (20 if bits == 20 else 40)
        print("generation band bits, ns/odd", band, (fixed + price * queue) / 2)


@dataclass(frozen=True)
class Stage:
    cutoff: int
    log_b: D
    ticks: int


def grid(parts):
    """These arrays belong to the offline check. The CPU only needs the current counters."""
    previous = 0
    non_emission = 2_201_000 + D(SIZE) / 1000
    discount = D(0)
    prices = iter(PRICES)
    price = next(prices)
    stages = []
    for power in range(43, 68):
        divisions = 64 if power < 64 else parts
        for part in range(divisions):
            cutoff = (2**power // divisions) * (divisions + part)
            if cutoff > 85 * 2**61:
                break
            width = cutoff - previous
            wide = cutoff > 2**64
            assert width >= 2**(54 if wide else 37)
            assert cutoff % (2**19 if wide else 2**23) == 0
            allowance = (width - 1) // 27_000_000_000_000 + 5
            assert width * 8 + (4000 + allowance) * 10**8 < (allowance - 1) * 2_200_000 * 10**8
            non_emission += PUBLISH + allowance
            non_emission += 3600 + width * D("1e-8") if wide else width * D("5e-9")
            t = D(cutoff).ln()
            radius = D(".000214") if wide else D(".00081")
            if cutoff < 2**50:
                radius = D(".01")
            center = 1 + 1/t + 2/t**2 + 6/t**3
            scale = cutoff / (2*t)
            upper = price * scale * (center + radius) - discount
            ticks = (ceil(non_emission + upper) + 1) * TICKS
            assert not stages or stages[-1].ticks < ticks
            stages.append(Stage(cutoff, t, ticks))
            if cutoff in (2**64, 2**66):
                new_price = next(prices)
                discount += (new_price - price) * scale * (center - radius)
                price = new_price
            previous = cutoff
    return stages


def times(ms):
    shared = 332198947 * 66899224 + TICKS
    step = shared + 332200996 * ms * (TICKS // 1000)
    reserve = 75 * DAY + shared + 332211232 * ms * (TICKS // 1000)
    assert step > 2_200_000 * TICKS
    return step, reserve


def check_original(stages, ms, endpoint, crossing):
    step, reserve = times(ms)
    index = next(j for j, s in enumerate(stages) if s.cutoff == endpoint)
    for day in (crossing - 1, crossing):
        counts = [int((day * DAY - reserve - s.ready * TICKS) // step)
                  for s in stages[:index+1]]
        earlier = [(stages[j], a-b) for j, (a, b) in enumerate(zip(counts, counts[1:])) if a > b]
        value = success(stages[index], earlier, counts[0], counts[-1])
        assert (value >= .5) == (day == crossing)
        print("old ms, day, score", ms, day, f"{value:.15f}")


def parameters(stages):
    t = stages[-1].log_b
    p = GAMMA_EXP * t / (LN2 * 332192808)
    s = 43 * LN2
    error = 12 * D("2.072") / (8192 * 26 * LN2) + D(2) / (SIZE - 2)
    error += (1/s - 1/t + 3/(2*s*s) + 1/(2*t*t)) / 210
    census = D(265801708855961769) / 2**61
    mean = SIZE * (26 * LN2 / t * census * (1-error) - D("3e-18"))
    assert mean > 2_970_000
    return p, mean


def exact_scores(stages, ms, days):
    """Forward launch indices and direct Decimal products for both sides of a crossing."""
    p, mean = parameters(stages)
    step, reserve = times(ms)
    t = stages[-1].log_b
    factors = []
    for stage in stages[:-1]:
        s = stage.log_b
        error = (1/s - 1/t + 3/(2*s**2) + 1/(2*t**2)) / 210 + D(2) / (stage.cutoff - 2)
        ratio = s/t * (1-error) - D("2e-16")
        assert D(".63") < ratio < 1
        factors.append(1 - p * ratio)
    for day in days:
        total, slack = divmod(day * DAY - reserve - stages[0].ticks, step)
        start = stages[0].ticks + slack
        indices = [(s.ticks - start + step - 1) // step for s in stages]
        assert indices[0] == 0 and 0 < indices[-1] < total <= 2_200_000
        product = D(1)
        for a, b, factor in zip(indices, indices[1:], factors):
            assert b >= a
            if b > a:
                product *= factor**(b-a)
        early = indices[-1]
        late = total - early
        gap = mean - total
        short = min(p * VAR / (4 * gap), (1 - (1-p)**total) * VAR / (VAR + gap**2))
        linear = 1 + p * early * VAR / (mean**2 * (1-p))
        curve = VAR * (2 * p * early / mean)**2 / 2
        value = 1 - (1-p)**late * (product * linear + curve) - short - D(".002002") - D(total)/2**128
        yield value, total, late


def crossing(stages, ms, reference):
    p, mean = map(float, parameters(stages))
    step, reserve = times(ms)
    t = float(stages[-1].log_b)
    variance = float(VAR)
    log_miss = log1p(-p)
    weights = []
    for stage in stages[:-1]:
        s = float(stage.log_b)
        error = (1/s - 1/t + 1.5/s**2 + .5/t**2) / 210 + 2 / (stage.cutoff - 2)
        weights.append(log1p(-p * (s/t * (1-error) - 2e-16)))

    def score(day):
        finish = day * DAY - reserve
        counts = [(finish - s.ticks) // step for s in stages]
        total, deep = counts[0], counts[-1]
        assert 0 < deep < total <= 2_200_000
        early = total - deep
        logs = fsum((a-b) * w for a, b, w in zip(counts, counts[1:], weights))
        slope = p * early * variance / (mean**2 * (1-p))
        curve = 2 * variance * (p * early / mean)**2
        short = min(p * variance / (4 * (mean-total)),
                    (1-exp(total * log_miss)) * variance / (variance + (mean-total)**2))
        return 1 - exp(deep * log_miss) * (exp(logs) * (1+slope) + curve) - short - .002002 - total/2**128

    low, high = reference - 20000, reference + 2000
    assert score(low) < .5 <= score(high)
    while high - low > 1:
        middle = (low + high) // 2
        if score(middle) >= .5:
            high = middle
        else:
            low = middle
    before, after = exact_scores(stages, ms, (low, high))
    assert before[0] < D(".5") <= after[0]
    assert abs(before[0] - D(score(low))) < D("1e-14")
    assert abs(after[0] - D(score(high))) < D("1e-14")
    print("stages, ms, day, years, saved, CPU years", len(stages), ms, high,
          round(high / 365.25, 6), round((reference - high) / 365.25, 6),
          round(stages[-1].ticks / YEAR, 6))
    print("previous, winning (score, trials, deep)", before, after)
    return high, before[0], after[0]


def rank_endpoints(stages, ms, day):
    """Enclose all eligible stopping scores with one prefix of first and second moments."""
    step, reserve = times(ms)
    counts = [max(0, (day * DAY - reserve - s.ticks) // step) for s in stages]
    total = counts[0]
    assert counts[-1] == 0
    pad = D("2e-16")
    x = y = xx = xy = yy = D(0)
    candidates = []
    for j, stage in enumerate(stages):
        deep = counts[j]
        if not deep:
            break
        t = stage.log_b
        if stage.cutoff >= 2**66:
            p, mean = parameters((stage,))
            early = total - deep
            coeff = (1/t - 1/(2*t*t)) / 210
            first = (x + coeff*y) / t - early*pad
            second = (xx + 2*coeff*xy + coeff**2*yy) / t**2 - 2*pad*first - early*pad**2
            assert 0 < second <= first <= early
            log_product = -p*first - p*p*second/2
            error = early*p**3 / (3 * (1-p))
            gap = mean - total
            short = min(p * VAR / (4 * gap), (1 - (1-p)**total) * VAR / (VAR + gap**2))
            late = (1-p)**deep
            scale = late * (1 + p * early * VAR / (mean**2 * (1-p)))
            offset = 1 - 2 * late * VAR * (p * early / mean)**2 - short - D(".002002") - D(total)/2**128
            floor = offset - scale * log_product.exp()
            ceiling = offset - scale * (log_product - error).exp()
            candidates.append((floor, ceiling, j))
        n = deep - counts[j+1]
        a = t - (1 + 3/(2*t)) / 210 - 2*t/(stage.cutoff - 2)
        x += n*a
        y += n*t
        xx += n*a*a
        xy += n*a*t
        yy += n*t*t
    floor, ceiling, winner = max(candidates)
    lead = floor - max(high for _, high, j in candidates if j != winner)
    assert lead > D("1e-18") and ceiling - floor < D("1e-12")
    print("ranking day, feasible, cutoff / 2^57, lead", day, len(candidates),
          stages[winner].cutoff // 2**57, float(lead))
    return winner, floor, ceiling


def main():
    component_checks()
    old = calendar()
    coarse = grid(64)
    fine = grid(1024)
    for ms, multiplier, day in ((0, 73, 50781390), (1, 84, 58210631)):
        endpoint = multiplier * 2**61
        check_original(old, ms, endpoint, day)
        for grid_points in (coarse, fine):
            end = next(i for i, s in enumerate(grid_points) if s.cutoff == endpoint)
            result, _, _ = crossing(grid_points[:end+1], ms, day)
        for offset in (-1, 1):
            adjacent = fine[:end + 1 + offset]
            print("adjacent, score", offset, next(exact_scores(adjacent, ms, (result,)))[0])
        print("passes ten-year threshold", day - result >= 3653)
        chosen, _, _ = rank_endpoints(fine, ms, result)
        refined, before, after = crossing(fine[:chosen+1], ms, day)
        for when, exact in ((refined - 1, before), (refined, after)):
            best, low, high = rank_endpoints(fine, ms, when)
            assert best == chosen and low - D("1e-30") <= exact <= high + D("1e-30")


if __name__ == "__main__":
    main()
