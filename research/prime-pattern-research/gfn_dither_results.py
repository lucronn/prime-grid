"""Replay both T4 endpoints and price them against the frozen prefix-recovery plan."""

from contextlib import redirect_stdout
from decimal import Decimal as D

from gfn_dither_replay import MAX_JOB, MIN_STEPS, YEAR, grid, phase_price, replay


ATTEMPTS = {
    "high": "cb5461e76c714f35b7070575bed09c01",
    "low": "5a0ab1f8a383463f8375553de31cf3d1",
}
# gfn_prefix_recovery.py, paired retry caps. Round first budgets down for savings.
PLANS = {
    "nominal": (1_654_351, 3_290_194, 3_336_494_473_885, D("109789.80")),
    "99%": (1_671_076, 3_323_430, 3_370_274_258_816, D("110872.35")),
}


def comparison(rows, arm):
    old = sum(row[0] for row in rows)
    new = sum(row[arm] for row in rows)
    refresh = sum(row[3] for row in rows)/48
    raw = sum(row[arm] < row[0] for row in rows)
    charged = sum(row[arm]+row[3]/48 < row[0] for row in rows)
    return 100*(1-new/old), 100*(1-(new+refresh)/old), raw, charged


def price(plan, gain, fee):
    jobs, retries, initial, reference = plan
    # No acceleration on retries. Extend the 5% premium to both additional fees.
    intervals = 318*jobs+D("1.05")*retries
    saved = initial*MIN_STEPS*gain/MAX_JOB
    net = (saved-intervals*683*fee/1000)/YEAR
    per_ms = intervals*684/(1000*YEAR)
    return (net, reference-net, 100*net/reference, reference/(reference-net),
            per_ms, net/per_ms, reference-net+100*per_ms)


def main():
    runs = {point: replay(point, key) for point, key in ATTEMPTS.items()}
    with redirect_stdout(None):
        rates = grid.two_term_rates()
        initial, _, _, _, _, difference, _ = grid.prices()
    assert difference > 0 and initial+31*grid.L*difference+16 < MAX_JOB
    rows = [row for run in runs.values() for phase in run for row in phase]
    fee = max(D(10), max(row[3] for row in rows))
    print("Draw, upload and refresh sensitivity in ms", fee)
    for arm, name in ((1, "dense"), (2, "paired")):
        prices = []
        print(name, "raw and refresh-inclusive % saved, raw and charged block wins")
        for i, rate in enumerate(rates):
            phase_prices = []
            for point, run in runs.items():
                phase = run[i]
                values = comparison(phase, arm)
                print(point, ("mixed", "plain")[i], *(round(x, 6) for x in values))
                for half in (phase[:4], phase[4:]):
                    if comparison(half, arm)[1] <= 0:
                        raise ValueError(f"{name} failed the refresh-inclusive half comparison")
                phase_prices.append(phase_price(phase, arm, rate))
            prices.append(max(phase_prices))
        print("Pooled", *(round(x, 6) for x in comparison(rows, arm)))
        gain = min(old-new for old, new in zip(rates, prices, strict=True))
        print("Calibrated mixed, plain and minimum gain in ms",
              *(round(x*1000, 8) for x in (*prices, gain)))
        if gain <= 0:
            print("Phase pricing gate failed")
            continue
        print("Years saved, total, %, speedup, years/ms, spare ms, total at +100 ms")
        for label, plan in PLANS.items():
            print(label, *(round(x, 6) for x in price(plan, gain, fee)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable receipt assertions")
    main()
