"""Matched standard/skipped interval timings and conservative per-phase pricing."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from math import isfinite

from gfn_discovery_cadence_rates import STEPS
from gfn_discovery_skipped_price import price


ARMS = "SK"
ROUNDS = range(8)
MIXED = tuple("SK" if arm == "S" else "KS" for arm in "SKKSKSSK")
ORDERS = (MIXED, tuple(order[::-1] for order in MIXED))


def validate(rows):
    expected = {(r, p, a) for r in ROUNDS for p in range(2) for a in ARMS}
    if rows.keys() != expected:
        raise ValueError("expected eight complete rounds of paired mixed and plain timings")
    previous = D(0)
    for r in ROUNDS:
        for phase, orders in enumerate(ORDERS):
            for arm in orders[r]:
                times = rows[r, phase, arm]
                if len(times) != 3 or not all(isinstance(t, D) and t.is_finite() and t > 0
                                              for t in times):
                    raise ValueError("expected positive finite Decimal event, wall and midpoint ms")
                if times[2] <= previous:
                    raise ValueError("timing midpoints violate the scheduled order")
                previous = times[2]


def phase_summary(rows, phase, clock, label, failures):
    """Compare sums over paired samples. Each arm performs the same work in a pair."""
    orders = ORDERS[phase]
    groups = {"all": ROUNDS, "early": range(4), "late": range(4, 8)}
    for order in ("SK", "KS"):
        groups[order] = [r for r in ROUNDS if orders[r] == order]
    for omit in ROUNDS:
        groups[f"omit {omit}"] = [r for r in ROUNDS if r != omit]
    times = {key: tuple(sum(rows[r, phase, arm][clock] for r in group) for arm in ARMS)
             for key, group in groups.items()}
    drift = []
    for arm, early, late in zip(ARMS, times["early"], times["late"], strict=True):
        drift.append(100*abs(late-early)/early)
        if 100*abs(late-early) > 2*early:
            failures.append(f"{label} {arm} drift")
    ratios = {key: k/s for key, (s, k) in times.items()}
    worst = max(ratios, key=ratios.get)
    if any(k >= s for s, k in times.values()):
        failures.append(f"{label} {worst} failed to save")
    means = tuple(t/(len(ROUNDS)*STEPS[phase]) for t in times["all"])
    leave_out = max(ratios[f"omit {r}"] for r in ROUNDS)
    print(label, "S/K ms/step, absolute drift %", *(round(x, 7) for x in (*means, *drift)))
    print(label, "saved % all/early/late/S first/K first/worst omission",
          *(round(100*(1-v), 6) for v in (ratios["all"], ratios["early"], ratios["late"],
                                          ratios["SK"], ratios["KS"], leave_out)))
    return times["all"], means, ratios[worst]


def evaluate(rows, peaks, sensors, setup_ms):
    """Return separate timing and pricing decisions for the two clocks combined."""
    if not __debug__:
        raise RuntimeError("enable paired timing and pricing checks")
    validate(rows)
    clocks, temperatures = zip(*sensors, strict=True)
    if any(not isfinite(t) for t in temperatures) or any(not isfinite(c) or c <= 0 for c in clocks):
        raise ValueError("invalid clock or temperature reading")
    print("SM MHz range and temperature range", min(clocks), max(clocks),
          min(temperatures), max(temperatures))
    failures = []
    if min(temperatures) < 74:
        failures.append("temperature below 74 C")
    with localcontext() as context:
        context.prec = 60
        summaries = []
        for clock, name in enumerate(("GPU", "wall")):
            phases = [phase_summary(rows, p, clock, f"{name} {phase}", failures)
                      for p, phase in enumerate(("mixed", "plain"))]
            s, k = (sum(totals[i] for totals, _, _ in phases) for i in range(2))
            print(name, "pooled S/K ms and saved %", s, k, round(100*(s-k)/s, 7))
            if 100*k > 99*s:
                failures.append(f"{name} pooled saving below 1%")
            summaries.append(phases)

        # Use the slower mean per arm, but keep ratios paired within each clock.
        means = {a: tuple(max(clock[p][1][i] for clock in summaries) for p in range(2))
                 for i, a in enumerate(ARMS)}
        ratios = tuple(max(clock[p][2] for clock in summaries) for p in range(2))
        print("Protective K/S mixed and plain ratios", *(round(r, 10) for r in ratios))
        print("Timing pass", not failures, *failures)
        return not failures, price(ratios, means, peaks, setup_ms)


def self_test():
    from gfn_discovery_cadence_cost import S_PEAKS

    def fixture(gpu=".98", wall=".98"):
        rows = {}
        for r in ROUNDS:
            for phase, orders in enumerate(ORDERS):
                t = D(4*STEPS[phase])
                for slot, arm in enumerate(orders[r]):
                    midpoint = D(10000*(1+4*r+2*phase+slot))
                    values = (t, t) if arm == "S" else (t*D(gpu), t*D(wall))
                    rows[r, phase, arm] = *values, midpoint
        return rows

    peaks = dict.fromkeys(ARMS, S_PEAKS)
    hot = [(630, 74)]*48
    with redirect_stdout(None):
        assert evaluate(fixture(".99", ".99"), peaks, hot, D(1)) == (True, True)
        assert evaluate(fixture(wall=".990001"), peaks, hot, D(0)) == (False, True)
        assert evaluate(fixture(), peaks, hot+[(600, 73)], D(0)) == (False, True)
        expensive = dict(peaks, K=(D(200), *S_PEAKS[1:]))
        assert evaluate(fixture(), expensive, hot, D(0)) == (True, False)
        for factor, passed in ((D("1.02"), True), (D("1.020001"), False)):
            rows = fixture()
            for r in range(4, 8):
                event, wall, stamp = rows[r, 1, "S"]
                rows[r, 1, "S"] = event*factor, wall, stamp
            assert evaluate(rows, peaks, hot, D(0))[0] == passed
        # Both halves win, but K ties when S opens. The pricing ratio reaches one.
        rows = fixture(".96", ".96")
        for phase, orders in enumerate(ORDERS):
            for r in ROUNDS:
                if orders[r] == "SK":
                    rows[r, phase, "K"] = (*rows[r, phase, "S"][:2], rows[r, phase, "K"][2])
        assert evaluate(rows, peaks, hot, D(0)) == (False, False)
        # Removing just round zero erases the mixed wall advantage.
        rows = fixture(".97", ".97")
        for r in ROUNDS:
            gpu, _, stamp = rows[r, 0, "K"]
            ratio = {0: D(".962"), 4: D(".986")}.get(r, D("1.004"))
            rows[r, 0, "K"] = gpu, ratio*rows[r, 0, "S"][1], stamp
        assert evaluate(rows, peaks, hot, D(0)) == (False, False)
    print("Synthetic pooled, thermal, boundary, drift, order and omission checks passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the synthetic timing checks")
    self_test()
