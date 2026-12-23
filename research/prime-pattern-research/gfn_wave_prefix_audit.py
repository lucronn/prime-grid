"""Constants and tariffs for prefix, within-group and whole-list calibration."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext

import gfn_wave_quantile_audit as ranks


HAIRCUT = D("5e-8")
RISK = D("1e-9")
GROUP_EXTRA = D("2.2e-6")
MAX_PROBABILITY = D("4.24e-7")


def group_debit(counts):
    n = counts[-1]
    span = max(b-a for a, b in zip([0]+counts[:-1], counts, strict=True))
    assert span <= 13600
    b = MAX_PROBABILITY
    terms = (n*b**2/(2*(1-b)), b, (13600*b)**2/24, D(n)/(1 << 64))
    assert sum(terms) < GROUP_EXTRA and RISK+GROUP_EXTRA == D("2.201e-6")
    print("Maximum group, four charges and total", span, *(f"{x:.14E}" for x in (*terms, sum(terms))))


def constants(count, width, density):
    eta = D(2*count+34912)/((1 << 55)-1)
    exponent = D(".101087296434")+D(".008053088075")+D(1)/(2*((1 << 55)-1))
    assert exponent < D(".11")
    inverse = D(".11").exp()
    maximum = D("1.781072417990198")*79*density/(ranks.HEIGHT-width)
    mass = count*maximum
    error = (2+mass)*eta*mass*inverse
    log_loss = (inverse-1)*maximum
    assert error < RISK and log_loss < HAIRCUT and maximum < MAX_PROBABILITY
    print("Density, eta, max b, T, error, log loss", density,
          *(f"{x:.14E}" for x in (eta, maximum, mass, error, log_loss)))


def price(cap, bits, retries, groups, fees, days):
    blocks = 3*cap+sum(min(cap, n) for n in groups)
    unit = fees.overhead+ranks.carry.MIXED*ranks.MIXED+ranks.carry.PLAIN*ranks.PLAIN
    initial = unit*cap-bits*ranks.MIXED+blocks*ranks.carry.L*(ranks.PLAIN-ranks.MIXED)
    repeat = retries*(fees.retry+D("1.05")*ranks.carry.SPAN*ranks.PLAIN)
    total = D("1517.5431112106")+(initial+repeat+fees.fixed+days*86400)/ranks.YEAR
    return total, blocks


def single_cohort(charges, adjusted, target, baseline, count, rate, minimum):
    groups, fees = charges
    incident = ranks.incidents
    p = D("1.781072417990198")*79*adjusted/ranks.HEIGHT
    dummy = p*D(".06").exp()
    debit = (incident.RESIDUAL+D(256)/((1 << 55)-1)+D("1e-19")+D("3.6e-8")+D("8e-9")
             +D("1e-5")+D("1e-8")+D("1e-30")+D("16e-9")+RISK+GROUP_EXTRA)
    lo, hi = 1569000, 1600000
    b = MAX_PROBABILITY
    first = lo-max(incident.GAPS)
    variance_loss = (count*b)**2/(8*(first+2))
    risk = count*b**2/(2*(1-b))+b+variance_loss+D(count)/(1 << 64)
    assert risk < GROUP_EXTRA and rate == D(".5397586675") and minimum == 118580

    def score(cap):
        starts, slow = incident.capacities(cap, incident.PAIRED)
        limits = starts+5000, slow
        missing = ranks.shortage(cap, count, rate)
        previous = D(0)
        result = -debit
        for gap in reversed(incident.GAPS):
            k = cap-gap
            assert 81*k <= incident.slow_limit(k)
            pressure = incident.pressure(k, incident.PAIRED, limits, D(1))[0]
            # Only the late exposure raises the conditional prime-rate floor.
            tilt = ranks.exposure(k)/k
            assert 0 < tilt < D(".06")
            miss = (1-p*tilt.exp())**k
            chord = miss*((1-dummy)**(-k)-1)/k
            lower = 1-miss-min(chord, dummy)*missing
            assert previous <= lower <= 1
            result += (lower-previous)*(1-pressure)
            previous = lower
        return result, limits, missing

    assert score(lo)[0] < target <= score(hi)[0]
    while hi-lo > 1:
        mid = (lo+hi)//2
        if score(mid)[0] >= target:
            hi = mid
        else:
            lo = mid
    selected, (starts, slow), missing = score(hi)
    neighbors = score(lo)[0], selected, score(hi+1)[0]
    assert neighbors[0] < target <= min(neighbors[1:])
    bits = hi*minimum
    total, blocks = price(hi, bits, starts, groups, fees, 5)
    premium = 100*(total-baseline)/baseline
    print("Single cohort cap, three adjacent scores", hi, *(round(x, 16) for x in neighbors))
    print("Minimum k, variance charge, group debit, L", first, f"{variance_loss:.14E}",
          f"{risk:.14E}", round(missing, 12))
    print("Bits, blocks, retries, slow", bits, blocks, starts, slow)
    print("Single total, added years, premium %, below .4%", round(total, 10),
          round(total-baseline, 10), round(premium, 10), premium < D(".4"))


def check(inputs, charges, density, target, old_cap, previous):
    plans, counts, widths, rates = inputs
    groups, fees = charges
    constants(counts[-1], widths[0], density)
    original, (attempts, _) = ranks.grid(old_cap, density, plans, counts, widths, rates)
    old = max((row for row in original if row[0] >= target), key=lambda row: row[2])
    baseline, _ = price(old_cap, old[2], attempts, groups, fees, 4)
    assert abs(baseline-previous) < D("1e-8")
    print("Original offset, margin, total", old[1], f"{old[0]-target:.12E}", round(baseline, 10))

    adjusted = density*(-HAIRCUT).exp()
    # Share the adjusted-rate grid. Only the final risk debit and day count differ.
    scores = {cap: ranks.grid(cap, adjusted, plans, counts, widths, rates)
              for cap in range(old_cap-1, old_cap+22)}
    for name, risk, days in (("Prefix", RISK, 4), ("Group", RISK+GROUP_EXTRA, 5)):
        cap = next(n for n, (rows, _) in scores.items() if max(rows)[0]-risk >= target)
        assert old_cap <= cap <= old_cap+20
        rows, (attempts, slow) = scores[cap]
        neighbors = [max(scores[n][0])[0]-risk for n in (cap-1, cap, cap+1)]
        assert neighbors[0] < target <= min(neighbors[1:])
        same = next(row for row in scores[old_cap][0] if row[1] == old[1])
        print(name, "cap, best offset, three adjacent nets, original plan net", cap,
              max(rows)[1], *(round(x, 16) for x in neighbors), round(same[0]-risk, 16))
        chosen = max((row for row in rows if row[0]-risk >= target), key=lambda row: row[2])
        score, offset, bits, jobs, lost = chosen
        total, blocks = price(cap, bits, attempts, groups, fees, days)
        print("Selected offset, score, margin, bits, blocks, retries, slow", offset,
              round(score-risk, 16), f"{score-risk-target:.12E}", bits, blocks, attempts, slow)
        print("Missing jobs, bits, total, additional years", round(jobs, 10), round(lost, 3),
              round(total, 10), round(total-baseline, 10))
    single_cohort(charges, adjusted, target, baseline, counts[-1], rates[-1], widths[-1])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the audit checks")
    with localcontext() as context:
        context.prec = 55
        with redirect_stdout(None):
            bill = ranks.tariff(4, ranks.carry.prices())
            groups = ranks.late_limits()
            witnesses = ranks.mean_floors()
        counts, widths = ranks.read_endpoints()
        assert counts[-1] == 3129803 and widths[0] == 898489
        group_debit(counts)
        rates = ranks.interpolate(counts, witnesses)
        inputs = tuple(ranks.schedules(counts, rates, widths)), counts, widths, rates
        check(inputs, (groups, bill), D(1), D(".500088250030704"), 1569772, D("112729.0328480757"))
        check(inputs, (groups, bill), D(".99"), D(".500088407581535"), 1585636, D("113852.3759929875"))
