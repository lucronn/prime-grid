"""Independent grouped-scan audit using the archived 42-bit work sums and targets."""

from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from math import comb

from flint import ctx

from gfn_discovery_height_blocks import delivery, depth
from gfn_discovery_pair_recovery import BILLS


WINDOWS = 322_930_246_719
YEAR = 31_557_600
STRESS = D("1.05")
ALARM = D("7.462e-12")
SQUARE = D(".006885231")
PRODUCT = D(".011020750")


def exponent(mean, first):
    if first <= mean:
        return D(0)
    return first * (D(first) / mean).ln() + mean - first


def cap(mean, scale=1):
    """Invert Bernstein by integer inequalities on the actual ticket lattice."""
    center = scale * mean

    def above(k):
        return 3 * (k - center)**2 > 44 * scale * (k + 2 * center)

    low = int(center)
    high = low + 1
    while not above(high):
        high = low + 2 * (high - low)
    while high - low > 1:
        mid = (high + low) // 2
        if above(mid):
            high = mid
        else:
            low = mid
    assert exponent(mean, D(high) / scale) >= 22
    return low


@dataclass(frozen=True)
class Exposure:
    severity: int
    mean: D
    incident: D
    single: D
    grouped: D
    surcharge: D


def laws(g, stress):
    for severity, rate in enumerate((".00622298", ".000169825"), 1):
        mean = D(rate) * D("1.00000002") * stress
        incident = 1 + ALARM - (-mean).exp()
        if severity == 1:
            single = mean**3 / 6 + ALARM
            grouped = (D(g**3) / 6 - comb(g, 3)) * mean**3 + g * ALARM
            surcharge = mean**2 / 2
        else:
            single = mean**2 / 2 + ALARM
            grouped = g**2 * mean**2 / 2 + g * ALARM
            surcharge = mean
        yield Exposure(severity, mean, incident, single, grouped, surcharge)


def funding(g, jobs, cases):
    groups = jobs * (298 // g)
    singles = 318 * jobs - g * groups
    scale = g - 2
    weights = sum(range(1, scale + 1))
    extras = [cap(groups * c.surcharge * weights / scale, scale) for c in cases]

    def need(tickets):
        slots = max(cap(groups * c.grouped + (singles + tickets) * c.single) for c in cases)
        trials = 318 * jobs + tickets
        basic = max(c.severity * cap(trials * c.mean) + extra
                    for c, extra in zip(cases, extras, strict=True))
        return basic + 16 * g * slots, slots

    tickets = 0
    while True:
        required, slots = need(tickets)
        if required <= tickets:
            break
        tickets = required
    assert required == tickets and need(tickets - 1)[0] > tickets - 1
    for c in cases:
        assert exponent((jobs + tickets) * c.single, 13) >= 22
        assert exponent((jobs + 12_000) * c.incident, 12_000 - 12 * 8 + 1) >= 22
    return tickets, slots


def quota(g, cases, density, baseline, target, repeat):
    groups = 298 // g
    singles = 318 - g * groups
    debit = depth.GRID.DEBIT + D(3) / ((WINDOWS << 22) - 1)
    probability = density * depth.GRID.PROBABILITY * (D(WINDOWS << 44).ln() / D(2).ln())
    moment = D(3 * 26_824_607**2 + 3_630_021_647) / 16
    moment += D(4652 * 26_824_607**2) / (2 * (2**19 - 1)**2)
    numerator = ((baseline + 99_999) // 100_000) * 27 * moment / 256
    common = 7 * D(-22).exp() + repeat

    def loss(c, n):
        risk = groups * c.grouped + singles * c.single + 318 * n * c.incident**8
        return risk + (groups * g**2 + singles) * c.single * c.incident / (1 - c.incident)

    # Advance the no-hit probability one job at a time up to the first crossing.
    missed = (1 - probability)**baseline
    previous = None
    for n in range(baseline, baseline + 50_000):
        fill = 1 - numerator / (n * (baseline + 50_000 - n)**3)
        score = fill * (1 - missed) * (1 - common - max(loss(c, n) for c in cases)) - debit
        if score >= target:
            assert previous is not None and previous < target
            return n, previous, score
        previous = score
        missed *= 1 - probability
    raise ArithmeticError("exhausted the prefix buffer")


def years(jobs, tickets, work_ms, g=0, slots=0, promoted=0):
    """Expand the integration branch in seconds, including six original service days."""
    late = WINDOWS - (1 << 26)
    screen = D("58.675") * YEAR * 5350 / 5300 * D("1.25")
    screen += late * D(".086546788") * D("1.25")**2 + ((late + 63) // 64) * D(".353919623")
    bridge = D(".1602131") + 1367 * D(".005")
    primary = D("51860.75775871159813891905") + 318 * bridge + D("1.160119797") + D(".002") * 13959
    retry = D("4708.2392289995") + STRESS * (bridge + D("1.160119797") + D(".002") * 683)
    fixed = screen + D("3759658051.256559642") + 6 * 86400 + jobs * primary + tickets * retry
    discount = 312_013_152 * (D("5.451383687508") - D("5.386190571241010"))
    discount += 1_048_234 * (D("5.423939039535") - D("5.350468649519841"))
    power = (work_ms - jobs * discount + tickets * STRESS * (1 << 20) * D("5.451383687508")) / 1000
    if g:
        correction = ((2**1552 - 1) << 661) + (2**1584 - 1) * (2**661 - 1)
        squares = (g * correction).bit_length() - 1 + 50 + 64
        merged = squares * SQUARE + (83 + 2 * g) * PRODUCT
        separate = g * (2295 * SQUARE + 42 * PRODUCT)
        stage = (g - 1) * (1 + 16 * PRODUCT)
        fixed += jobs * (298 // g) * (merged + stage - separate)
        fixed += tickets * (30 * g + 1) + (slots + 1) * 2_400_000 + 3 * 86400
        ordinary = 8225 + D("1.10") * (332_824_911 * SQUARE + 27_564_743 * D(".012741798")
                                        + 3 * D("23.362664"))
        fixed -= (82 - 2 * promoted) * ordinary
    return (fixed + power) / YEAR, (fixed + STRESS * power) / YEAR


def audit():
    repeat = max(338 * c.single + 318 * c.incident**8 + (-exponent(338 * c.incident, 21)).exp()
                 for c in laws(3, STRESS))
    print("yield rate g jobs tickets slots promotions adjacent_low adjacent_high normal_years slow_years")
    references = map(D, ("95750.485438", "96701.898831", "100753.859369"))
    for density, row, reference in zip((D(1), D(".99"), D(".95")), BILLS, references, strict=True):
        baseline, grants, paired, _, old_work, paired_work = row[:6]
        target, original = delivery(baseline, density, WINDOWS)
        assert original == grants and round(years(baseline, grants, D(old_work))[0], 6) == reference
        for stress in (D(1), STRESS):
            for g in range(3, 13):
                cases = tuple(laws(g, stress))
                n, before, achieved = quota(g, cases, density, baseline, target, repeat)
                tickets, slots = funding(g, n, cases)
                first = next(k for k in range(1, slots + 2) if exponent((slots + 1) * repeat, k) >= 22)
                assert n >= paired
                work = D(paired_work) + (n - paired) * 332_824_911 * D("5.451383687508")
                normal, slow = years(n, tickets, work, g, slots, first - 1)
                print(density, stress, g, n, tickets, slots, first - 1, round(before, 18),
                      round(achieved, 18), round(normal, 9), round(slow, 9))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all bound checks")
    with localcontext() as context, ctx.workprec(224):
        context.prec = 65
        audit()
