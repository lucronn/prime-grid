"""Two-stage GFN cost and count bounds with an arbitrary deterministic prefix."""

from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from itertools import combinations_with_replacement, product
from math import ceil, exp, expm1, fsum, log, log1p, sqrt
from unittest.mock import patch

import gfn_bases as base
import gfn_depth_mix as mix
from gfn_wide_price import seconds


C0 = base.SURVIVORS32
GUARD = 3_370_000
EXTRA = 320_000
REPLAY = 3_872_501.972040332


def positive(gap, variance):
    """Upper bound on E[(X−cut)_+] when the threshold exceeds the mean."""
    assert gap >= 0 and variance >= 0
    return variance/(2*(sqrt(gap*gap+variance)+gap)) if variance else 0.


def controls():
    count = 0
    for c in range(2, 8):
        states = [(t, s) for t in range(c+1) for s in range(t+1)]
        for (t0, s0), (t1, s1) in combinations_with_replacement(states, 2):
            mt, ms = (t0+2*t1)/3, (s0+2*s1)/3
            if ms < 1:
                continue
            vt, vs = 2*(t0-t1)**2/9, 2*(s0-s1)**2/9
            for n in range(1, int(ms)+1):
                for cap in range(ceil(mt), c+1):
                    # All final survivors placed last in intermediate order.
                    a = max(0, n-max(0, s0-max(0, t0-cap)))
                    b = max(0, n-max(0, s1-max(0, t1-cap)))
                    shortage = positive(ms-n, vs)+positive(cap-mt, vt)
                    assert (a+2*b)/3 <= shortage+1e-12
                    miss = (.8**(n-a)+2*.8**(n-b))/3
                    assert miss <= .8**n+(1-.8**n)*shortage/n+1e-12
                    count += 1
    # An upper bound on intermediate supply cannot follow from a lower one.
    assert max(0, 8-(10-4)) == 2
    x = 6626/8192
    q = (GUARD+1)/C0
    divergence = x*log(x/q)+(1-x)*log((1-x)/(1-q))
    print("Small joint laws and one-sided KL tail", count, exp(-8192*divergence))


@dataclass(frozen=True)
class Plan:
    stage: int
    cap: int
    prefix: int
    years: float
    loss: float
    score: float


def audit(archive, plan, bits, factor, law, n, extra, upper):
    """Recompute powers, positive parts, prefix hazards and total calendar."""
    population = D(C0+extra)
    mean = D(str(law.supply))*population*32/bits
    gap = mean-n
    loss = ((gap**2+law.dispersion*mean).sqrt()-gap)/2
    if upper is not None and plan.cap < population:
        u = D(str(upper))*population*32/plan.stage
        excess = plan.cap-u
        loss += ((excess**2+law.dispersion*u).sqrt()-excess)/2
    assert abs(float(loss)-plan.loss) < 1e-7
    rate = D(str(law.rates))
    miss = (1-D(str(mix.GAMMA))*rate*bits/mix.HEIGHT)**n
    miss += (1-miss)*loss/n
    k = plan.prefix
    total = D(str(archive.total))
    prefix = D(str(fsum(archive.raw[:k])))

    def score(hazard):
        return 1-miss*(1-D(".2366")*rate)**(hazard/total)-2*base.DEBIT

    actual = score(prefix)
    before = score(prefix-D(str(archive.raw[k-1])))
    assert before < base.FLOOR <= actual and abs(float(actual)-plan.score) < 1e-12
    screen = 60+60*population
    screen += 60*D(str(factor))*((2**(plan.stage-61)-1)*population
                         +(2**(bits-61)-2**(plan.stage-61))*plan.cap)
    steps = int(archive.steps[k])
    mersenne = (D("1.01")*steps+k*(360525+10+96*1033))*D(".007261895029052734")+4624*k
    drain = (360525+40+7680)*D(".7898870832577813")+11*D("196.405")
    fixed = 100*base.YEAR+41*3_045_904+drain
    if extra:
        fixed += 82*D("3872501.97204033170")
    price = (fixed+screen+mersenne+n*(D("2298973.89670126790")+int(bool(extra))))/base.YEAR
    assert abs(float(price)-plan.years) < 1e-6
    return float(before), steps, float(screen/base.YEAR)


def study(archive, bits, factor, law, extra, upper, *, quiet=False):
    c = C0+extra
    with patch.object(base, "SURVIVORS32", c), patch.object(
            archive, "slot", archive.slot+int(bool(extra))):
        original = mix.optimize(archive, bits, law)
        m, h, full = mix.assumptions(bits, law)
        slot = archive.slot
    n = original.gfn
    fixed = archive.fixed+(82*REPLAY if extra else 0)+60
    shortage = positive(m-n, law.dispersion*m)
    end = seconds(bits, factor, 60)

    def price(stage, cap, overflow):
        loss = shortage+overflow
        assert 0 <= loss < n
        missed = log1p(expm1(-h*n)*(1-loss/n))
        required = (mix.TARGET+missed)/full
        k = int(archive.share.searchsorted(required))
        assert 1 <= k <= mix.COUNT
        screen = seconds(stage, factor, 60)
        fees = c*screen+cap*(end-screen)
        years = (fixed+n*slot+archive.price[k]+fees)/base.YEAR
        score = -expm1(missed-full*archive.share[k])-mix.DEBITS
        return Plan(stage, cap, k, years, loss, score)

    uncapped = price(61, c, 0.)
    assert uncapped.prefix == original.mersenne
    known = price(61, c-1566, 0.)
    guard = price(61, GUARD+extra, 0.)
    options = [uncapped]
    for stage in range(61, bits):
        u = upper*c*32/stage
        caps = {ceil(u), c, *range(10_000*ceil(u/10_000), c, 10_000)}
        for cap in sorted(caps):
            overflow = positive(cap-u, law.dispersion*u) if cap < c else 0.
            options.append(price(stage, cap, overflow))
    best = min(options, key=lambda x: x.years)
    assert best.years <= uncapped.years
    if quiet:
        return uncapped, guard, best, n
    print("b, factor, extra, supply, upper, n", bits, factor, extra, law.supply, upper, n)
    for label, item in (("uncapped", uncapped), ("guard", guard), ("moment", best)):
        previous, steps, screen = audit(archive, item, bits, factor, law, n, extra,
                                        upper if label == "moment" else None)
        print(label, item.stage, item.cap, item.prefix, f"{item.years:.6f}", f"{item.loss:.4f}",
              f"{previous:.12f}", f"{item.score:.12f}", steps, f"{screen:.5f}")
    print("Years saved known/guard/moments, percentages, speedup",
          uncapped.years-known.years, uncapped.years-guard.years, uncapped.years-best.years,
          100*(1-best.years/uncapped.years), uncapped.years/best.years)
    if bits == 67 and law == mix.Law() and upper == 1.05:
        raw = base.RAW+(1_848_279 if extra else 0)
        prior = uncapped.years+(60*raw-60+c*(15360-end))/base.YEAR
        assert round(prior, 2) == (144835.20 if extra else 144980.43)
        print("Old price and changes from shallow/width/hour",
              prior, (60*raw-60)/base.YEAR, c*(15360-end)/base.YEAR, 3540/base.YEAR)
        if not extra:
            assert (n, uncapped.prefix) == (1_696_609, 244_527)
            u = 1.10*c*32/61
            overflow = positive(2_440_000-u, 100*u)
            test_n = 1_697_324
            check = positive(m-test_n, 100*m)+overflow
            log_miss = log1p(expm1(-h*test_n)*(1-check/test_n))
            score = -expm1(log_miss-full*archive.share[uncapped.prefix])-mix.DEBITS
            assert abs(score-.50008769613) < 1e-10
            years = uncapped.years+((test_n-n)*slot+(2_440_000-c)*(end-60))/base.YEAR
            print("Independent example score, matched years, raw-stage years",
                  score, years, years+((base.RAW-c)*60-60)/base.YEAR)


def calibrated(archive):
    """Use the authenticated, already audited timing windows only."""
    import json
    import gfn_screen_replay as timing

    root = timing.RACE/("cuda-"+timing.Trial.name)/timing.ATTEMPT
    receipt = root/"report.json"
    assert timing.digest(receipt) == timing.REPORT
    rows = json.loads(receipt.read_bytes())["trial"].splitlines()
    times = [timing.Window(int(r[1]), int(r[3]), int(r[4]), float(r[5]), float(r[6]))
             for r in map(str.split, rows) if r and r[0] == "WINDOW"]
    assert len(times) == 23 and not timing.compare(times[:-1]) and not timing.compare(times[-1:])
    incremental = timing.prices(times, "separate")
    factor = incremental[62]/60
    for b in mix.DEPTHS:
        assert abs(seconds(b, factor, 60)-60-incremental[b]) < 1e-8
    for multiplier, extra in product((1, 2), (0, EXTRA)):
        for law, upper in ((mix.Law(), 1.05), (mix.Law(), 1.10), (mix.Law(.80, 200, .99), 1.10)):
            grid = {b: study(archive, b, multiplier*factor, law, extra, upper, quiet=True)
                    for b in mix.DEPTHS}
            print("Calibrated multiplier, extra, supply, upper", multiplier, extra, law.supply, upper)
            prices = []
            for index, label in enumerate(("uncapped", "guard", "moment")):
                b = min(grid, key=lambda depth: grid[depth][index].years)
                plan, n = grid[b][index], grid[b][-1]
                previous, steps, screen = audit(archive, plan, b, multiplier*factor, law, n,
                                                extra, upper if index == 2 else None)
                print(label, b, n, plan.stage, plan.cap, plan.prefix, f"{plan.years:.6f}",
                      f"{plan.loss:.4f}", f"{previous:.12f}", f"{plan.score:.12f}", steps, f"{screen:.6f}")
                prices.append(plan.years)
                if index == 0 and not extra:
                    raw = plan.years+((base.RAW-C0)*(60+multiplier*incremental[b])-60)/base.YEAR
                    print("Raw reference", raw)
                    if multiplier == 1 and law == mix.Law():
                        assert round(raw, 2) == 141_860.41
            print("Guard and moment years saved, moment percentage and speedup",
                  prices[0]-prices[1], prices[0]-prices[2],
                  100*(1-prices[2]/prices[0]), prices[0]/prices[2])


if __name__ == "__main__":
    controls()
    with localcontext() as ctx:
        ctx.prec = 55
        data = mix.Archive()
        for (bits, factor), addition in product(((67, 4), (65, 16)), (0, EXTRA)):
            for law, upper in ((mix.Law(), 1.05), (mix.Law(), 1.10), (mix.Law(.80, 200, .99), 1.10)):
                study(data, bits, factor, law, addition, upper)
        calibrated(data)
