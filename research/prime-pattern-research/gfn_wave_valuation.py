"""Price the expensive plain phase on the same 46-bit-conditioned wave campaign."""

from contextlib import redirect_stdout
from dataclasses import replace
from decimal import Decimal as D, localcontext
from itertools import combinations_with_replacement, product

from flint import arb, ctx

import gfn_joint_exposure as exposure
import gfn_ring_sustained_replay as sustained
import gfn_wave_replay as wave
import gfn_wave_supply as supply
from gfn_progression_budget import discounts


WAVES = ("96d9424704724f59864e8f79326a6e71", "8ed07441f21e4a7a8a1224e7cb87a05b")
RINGS = (("four", "cfb64521e0dc4b78b0b6d2611cf66051"),
         ("one", "0c386b95c9004fcab689690c705d7445"))
PREVIOUS = (D("112825.407822"), D("113952.915490"))
STATS = (92_218, 8_018_984, 7_899_450, 2_996_027_060)
MASS = "1.062268191059"
DEFICIT = ".015386471596"
CHORD = ".412062186205"


def upper_blocks(paid, tails):
    return 3*paid+sum(min(paid, count) for count in tails)


def controls():
    """Exhaust small deficit and layer bounds with integer arithmetic."""
    subsets = layers = 0
    for entries in combinations_with_replacement(range(5), 5):
        # Deficits measured in quarters, compatibility ranges from 0 to 1.
        losses = [max(0, 2-f) for f in entries]
        for minimum in range(1, 6):
            worst = sum(losses[:minimum])
            for flags in product((0, 1), repeat=5):
                chosen = [x for x, flag in zip(losses, flags) if flag]
                assert minimum*sum(chosen) <= worst*max(minimum, len(chosen))
                subsets += 1
        tails = [sum(a >= j for a in entries) for j in range(1, 5)]
        for paid in range(6):
            assert upper_blocks(paid, tails) == sum(3+a for a in entries[5-paid:])
            layers += 1
    print("Exact small subset and tail controls", subsets, layers)


def certify():
    """Direct KL tests at outward endpoints for the seven existing sample risks."""
    m, negative, positive, squares = STATS
    rows = supply.gram.ROWS
    scale = arb(33*supply.gram.ALLOWED)/246_723
    risk = arb(str(supply.gram.RISK))
    level = -risk.log()

    def test(empirical, count, endpoint, upper):
        if upper:
            assert endpoint > empirical
        else:
            assert endpoint < empirical
        cost = empirical*(empirical/endpoint).log()
        cost += (1-empirical)*((1-empirical)/(1-endpoint)).log()
        assert count*cost > level
        return endpoint

    rate = arb(m)/supply.gram.DRAWS
    mass_low = test(rate, supply.gram.DRAWS, arb(MASS)/scale, False)*scale
    mass_high = test(rate, supply.gram.DRAWS, arb("1.10616559472751")/scale, True)*scale
    moment = test(arb(squares)/(m*m*(rows//2)), rows//2, arb(".000687653008071"), True)

    def deficit(total, upper):
        bias = test(arb(total)/(rows*m), rows, arb(upper), True)
        a = arb(1)/20
        exponent = (-a*bias+((1-a).log()+a)*moment.sqrt())*supply.gram.POPULATION/supply.MINIMUM
        return (1-(exponent-level/m).exp())/(2*a)

    lower_loss = deficit(negative, ".002463370946088")
    upper_loss = deficit(positive, ".002436838426310")
    assert lower_loss < arb(DEFICIT) and 1-(-mass_low/2).exp() > arb(CHORD)
    survival = (-mass_high*(arb(1)/2+upper_loss)-arb(1)/(2*(supply.FIRST-1))).exp()
    assert survival > arb(".565536617754")
    for count, prefix in zip(supply.SURVIVORS, supply.PLAN.counts, strict=True):
        assert count*survival > prefix*arb(str(supply.PLAN.alpha))
    assert (1+arb(34912)/(supply.FIRST-1))/2 < arb(".505")
    debit = 15*supply.gram.RISK+(7+6+4)*supply.CAP_RISK
    assert debit <= D("2e-8")
    print("Minimum survival, maximum deficit, total risk", survival.str(15), lower_loss.str(15), debit)


def cap(size):
    """Freedman count bound, extending small sets only for the mean deficit."""
    deficit = arb(DEFICIT)*max(size, supply.MINIMUM)
    removed = (size-2*deficit)*arb(CHORD)
    if not removed > 0:
        return size
    mean = size-removed
    variance = arb(".505")*size
    step = arb(size)/supply.FIRST
    level = -arb(str(supply.CAP_RISK)).log()
    z = level*step/3
    cutoff = mean+z+(z*z+2*level*variance).sqrt()
    limit = int(cutoff.floor().unique_fmpz())
    delta = limit+1-mean
    assert delta > 0 and delta**2 > 2*level*(variance+step*delta/3)
    assert limit < cutoff < limit+1
    return min(size, limit)


def groups():
    with redirect_stdout(None):
        widths = exposure.cyclic.schedule_inputs()[0]
        _, removal = supply.rates(STATS, D(33*supply.gram.ALLOWED)/246_723)
    sizes = [supply.SURVIVORS[-1]-m for m in supply.SURVIVORS[:-1]]
    wave_caps = [supply.cap(t, removal) for t in sizes]
    suffixes = list(map(cap, sizes))
    assert suffixes[:-1] == wave_caps[:-1] and suffixes[-1] < wave_caps[-1]
    hist = exposure.campaign.prior.phase.HIST
    assert sum(hist) == supply.gram.POPULATION and len(hist) == 7
    tails = [sum(hist[a:]) for a in range(1, len(hist))]
    bounds = list(map(cap, tails))
    unpadded = [supply.cap(t, removal) for t in tails]
    assert all(x <= y <= n for x, y, n in zip(bounds, unpadded, tails, strict=True))
    print("40-bit upper tails, ordinary caps, padded caps", tails, unpadded, bounds)
    print("Suffix caps", suffixes)
    return widths, wave_caps, suffixes, tails, unpadded, bounds


def prices():
    """Rebuild both matched screen and cooperative arithmetic prices offline."""
    with redirect_stdout(None):
        trials = [wave.verify(i, wave.receipt(i, attempt)) for i, attempt in enumerate(WAVES)]
        runs = [sustained.parser.replay(point, key) for point, key in RINGS]
        rates, draw, export = sustained.cross.prices(runs, sustained.previous())
        plans = exposure.study()
    assert all(result.passed for result in trials)
    mixed, plain = rates[sustained.V]
    assert 0 < mixed < plain
    year = exposure.campaign.YEAR
    raw = (5 << 57)-(1 << 48)
    batches, left = divmod(raw, 64*wave.WIDTH)
    assert left == 0
    previous_screen = D("1.25")*raw*exposure.campaign.paired.WORST/year
    screen = previous_screen*max(result.worst_ratio for result in trials)
    screen += (86400+batches*max(result.setup for result in trials))/year
    print("Cooperative ms, previous and matched high screen years", mixed, plain,
          round(previous_screen, 9), round(screen, 9))
    return plans, (mixed, plain, draw, export), previous_screen-screen


def study():
    controls()
    certify()
    widths, wave_caps, suffixes, tails, unpadded, bounds = groups()
    plans, fees, screen_gain = prices()
    mixed, plain = fees[:2]
    year = exposure.campaign.YEAR
    span = exposure.campaign.carry.L
    assert widths[0]+9*span < exposure.campaign.carry.MIXED
    for (case, extra), recorded in zip(plans, PREVIOUS, strict=True):
        jobs = case.jobs
        assert case.high == upper_blocks(jobs, tails)
        old = case.price(*fees)
        before = old.total+extra
        matched = before-screen_gain
        assert round(matched, 6) == recorded
        print("Density, jobs, score, earlier, wave", case.density, jobs, round(case.score, 15),
              round(before, 9), round(matched, 9))

        wave_width = discounts(jobs, widths, wave_caps, [])[0]
        width = discounts(jobs, widths, suffixes, [])[0]
        high = upper_blocks(jobs, bounds)
        assert case.low <= high <= upper_blocks(jobs, unpadded) <= case.high
        assert width > wave_width > case.width
        bill = replace(case, high=high, width=width).price(*fees)
        assert (old.fixed, old.screen, old.retries) == (bill.fixed, bill.screen, bill.retries)
        revised = bill.total+extra-screen_gain
        valuation = (case.high-high)*span*(plain-mixed)/(1000*year)
        first = (wave_width-case.width)*mixed/(1000*year)
        last = (width-wave_width)*mixed/(1000*year)
        saving = matched-revised
        assert abs(saving-valuation-first-last) < D("1e-40") and saving > 10
        print("Plain blocks and width credits", case.high, high, case.width, wave_width, width)
        simple = (case.high-upper_blocks(jobs, unpadded))*span*(plain-mixed)/(1000*year)
        print("Saved years, unpadded valuation, padded valuation, six widths, seventh",
              *(round(x, 9) for x in (simple, valuation, first, last)))
        print("Revised, incremental saved, %, speedup, combined saved, %, speedup",
              *(round(x, 9) for x in (revised, saving, 100*saving/matched, matched/revised,
                                     before-revised, 100*(before-revised)/before, before/revised)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable supply and pricing checks")
    with localcontext() as context, ctx.workprec(192):
        context.prec = 60
        study()
