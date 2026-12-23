"""Equal-marker full interval timing, order diagnostics and conservative phase rates."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction

from gfn_discovery_match_rates import V_RATES
from gfn_discovery_ordinary_stress import RATES as S_RATES


STEPS = (1584, 1537)
MIXED = ("FSV", "SVF", "VFS", "VSF", "FVS", "SFV")
ORDERS = (MIXED, tuple(order.translate(str.maketrans("FS", "SF")) for order in MIXED))
HALVES = (range(3), range(3, 6))
ARMS = "VSF"


def validate(rows):
    """Check every clock and the slot moments of the actual chronological order."""
    expected = {(r, phase, arm) for r in range(6) for phase in range(2) for arm in ARMS}
    if rows.keys() != expected:
        raise ValueError("expected exactly six mixed and plain triples")
    previous = D(0)
    slots = {(phase, arm): [] for phase in range(2) for arm in ARMS}
    for r in range(6):
        for phase, orders in enumerate(ORDERS):
            for j, arm in enumerate(orders[r]):
                times = rows[r, phase, arm]
                if len(times) != 3 or not all(isinstance(t, D) and t.is_finite() and t > 0 for t in times):
                    raise ValueError("expected positive finite event, wall and midpoint milliseconds")
                if times[2] <= previous:
                    raise ValueError("midpoints out of chronological order")
                previous = times[2]
                slots[phase, arm].append(6*r + 3*phase + j)
    for phase, orders in enumerate(ORDERS):
        assert len(set(orders)) == 6
        for half in HALVES:
            for arm in ARMS:
                assert {slots[phase, arm][r] % 3 for r in half} == {0, 1, 2}
        for power in (1, 2):
            assert len({sum(t**power for t in slots[phase, arm]) for arm in ARMS}) == 1
    assert len({sum(t**3 for phase in range(2) for t in slots[phase, arm]) for arm in "FS"}) == 1


def elapsed_contrast(rows, phase, half):
    """Return weighted event and wall log F/S ratios, conditioning on the observed midpoints."""
    pairs = [(rows[r, phase, "F"], rows[r, phase, "S"]) for r in half]
    times = [(Fraction(f[2]), Fraction(s[2])) for f, s in pairs]
    delta = [a-b for a, b in times]
    m0, m1, m2 = ((a+b)/2 for a, b in times)
    gaps = (m2-m1, m2-m0, m1-m0)
    weights = [gap / abs(d) for gap, d in zip(gaps, delta, strict=True)]
    # Exact cancellation of both the linear and quadratic terms precedes rounding.
    for power in (1, 2):
        assert sum(w*(a**power-b**power) for w, (a, b) in zip(weights, times, strict=True)) == 0
    total = sum(weights)
    fractions = [w/total for w in weights]
    normalized = [D(w.numerator)/w.denominator for w in fractions]
    return tuple(sum(w*(f[j]/s[j]).ln() for w, (f, s) in zip(normalized, pairs, strict=True))
                 for j in (0, 1))


def transfer(rows, phase, groups):
    """Retain paired ratios within each of the six samples, then apply the rate floors."""
    steps = STEPS[phase]
    samples = []
    for group in groups.values():
        times = [[rows[r, phase, arm][0] for r in group] for arm in ARMS]
        samples.append(tuple(sum(c)/(steps*len(group)) for c in times))
    for half in HALVES:
        samples.append(tuple(max(rows[r, phase, arm][0] for r in half)/steps for arm in ARMS))
    assert len(samples) == 6
    peak_v, peak_s, peak_f = map(max, zip(*samples, strict=True))
    v_star = max(V_RATES[phase], peak_v)
    s_star = max(S_RATES[phase], peak_s, v_star*max(s/v for v, s, f in samples))
    f_star = max(peak_f, v_star*max(f/v for v, s, f in samples), s_star*max(f/s for v, s, f in samples))
    print("MP"[phase], "event ms/step V S F raw peaks and transferred",
          *(round(x, 12) for x in (peak_v, peak_s, peak_f, v_star, s_star, f_star)))
    return v_star, s_star, f_star


def savings(totals):
    return tuple(100*(1-totals["F"]/totals[ref]) for ref in "SV")


def phase_timing(rows, phase, groups, clock, name, failures):
    """Use interval totals for comparable work. Each group has three rounds."""
    totals = {label: {a: sum(rows[r, phase, a][clock] for r in group) for a in ARMS}
              for label, group in groups.items()}
    first, second = totals["early"], totals["late"]
    phase_sum = {a: first[a]+second[a] for a in ARMS}
    drift = {a: abs(second[a]/first[a]-1) for a in ARMS}
    print(name, "mean ms/step V S F, absolute drift % V S F",
          *(round(phase_sum[a]/(6*STEPS[phase]), 9) for a in ARMS),
          *(round(100*drift[a], 6) for a in ARMS))
    for arm in ARMS:
        if drift[arm] > D(".02"):
            failures.append(f"{name} {arm} drift")
    report = []
    for label, times in {"all": phase_sum, **totals}.items():
        fs, fv = savings(times)
        report.append(f"{label} {fs:.6f} {fv:.6f}")
    print(name, "F savings % against S and V", *report)
    for label, times in totals.items():
        for ref in "SV":
            if times["F"] >= times[ref]:
                failures.append(f"{name} {label} F vs {ref}")


def evaluate(rows):
    """Return V, S, F milliseconds per step by phase and the timing decision alone."""
    if not __debug__:
        raise RuntimeError("enable schedule and contrast checks")
    validate(rows)
    with localcontext() as context:
        context.prec = 60
        failures = []
        calibrated, contrasts = [], []
        for phase, orders in enumerate(ORDERS):
            groups = dict(early=HALVES[0], late=HALVES[1])
            for label in ("FS", "SF"):
                groups[label] = [r for r, order in enumerate(orders) if order.replace("V", "") == label]
                assert len(groups[label]) == 3
            calibrated.append(transfer(rows, phase, groups))
            contrasts.extend(elapsed_contrast(rows, phase, half) for half in HALVES)
            for clock, metric in enumerate(("event", "wall")):
                phase_timing(rows, phase, groups, clock, "MP"[phase]+" "+metric, failures)

        for clock, metric in enumerate(("event", "wall")):
            rounds = [{a: sum(rows[r, phase, a][clock] for phase in range(2)) for a in ARMS}
                      for r in range(6)]
            pooled = {a: sum(t[a] for t in rounds) for a in ARMS}
            if clock == 0 and 100*pooled["F"] > 99*pooled["S"]:
                failures.append("pooled event F vs S below 1%")
            reduced = [savings({a: pooled[a]-t[a] for a in ARMS}) for t in rounds]
            print(metric, "pooled F savings % vs S V, worst leave-one-round vs S V",
                  *(round(x, 7) for x in savings(pooled)),
                  *(round(min(c), 7) for c in zip(*reduced, strict=True)))
            logs = [pair[clock] for pair in contrasts]
            print(metric, "quadratic-adjusted F/S savings % by half M M P P and equal mean log",
                  *(round(100*(1-x.exp()), 7) for x in (*logs, sum(logs)/4)))
        print("Timing gate", not failures, *failures)
        return dict(zip(ARMS, zip(*calibrated, strict=True), strict=True)), not failures


def self_test():
    def fixture(ratio):
        rates = {"S": D(5), "F": D(5)*D(ratio), "V": D("6.25")}
        rows = {}
        for r in range(6):
            for phase, orders in enumerate(ORDERS):
                for j, arm in enumerate(orders[r]):
                    event = rates[arm]*STEPS[phase]
                    slot = 6*r+3*phase+j+1
                    rows[r, phase, arm] = event, event+1, D(12000*slot+slot**2)
        return rows

    with localcontext() as context, redirect_stdout(None):
        context.prec = 60
        rows = fixture(".99")
        rates, passed = evaluate(rows)
        assert passed and rates["V"] == V_RATES and rates["S"] == S_RATES
        assert rates["F"] == tuple(rate*D(".99") for rate in S_RATES)
        assert not evaluate(fixture(".990001"))[1]
        # Only the FS order mean exposes the high F/S ratio. An overall mean
        # or either half's componentwise peaks would understate the transfer.
        order_case = fixture(".70")
        for r, order in enumerate(ORDERS[0]):
            v = r, 0, "V"
            order_case[v] = 5*D(STEPS[0]), *order_case[v][1:]
            if order.index("F") < order.index("S"):
                s = r, 0, "S"
                order_case[s] = 4*D(STEPS[0]), *order_case[s][1:]
        transferred, stable = evaluate(order_case)
        assert not stable and transferred["S"][0] == V_RATES[0]
        assert transferred["F"][0] == V_RATES[0]*D(".875")
        for invalid in (D(0), D("NaN"), D("Infinity"), D(-1)):
            bad = dict(rows)
            bad[0, 0, "S"] = (invalid, *bad[0, 0, "S"][1:])
            try:
                evaluate(bad)
            except ValueError:
                continue
            raise AssertionError("invalid event accepted")
        bad = dict(rows)
        bad[0, 0, "F"] = rows[0, 0, "S"]
        try:
            evaluate(bad)
        except ValueError:
            pass
        else:
            raise AssertionError("midpoint tie accepted")

        # Reverse one wall-order comparison with the event data unchanged.
        bad = fixture(".98")
        for r, order in enumerate(ORDERS[0]):
            if order.index("F") < order.index("S"):
                event, wall, stamp = bad[r, 0, "F"]
                bad[r, 0, "F"] = event, rows[r, 0, "S"][1], stamp
        assert not evaluate(bad)[1]
        for scale, expected in ((D("1.02"), True), (D("1.020001"), False)):
            bad = dict(rows)
            for r in HALVES[1]:
                event, wall, stamp = bad[r, 1, "V"]
                bad[r, 1, "V"] = event*scale, wall, stamp
            assert evaluate(bad)[1] == expected

        # Exact midpoint weights eliminate an injected quadratic log-clock trend.
        for key, (event, wall, stamp) in rows.items():
            trend = (stamp/10**8 + stamp**2/10**14).exp()
            rows[key] = event*trend, wall*trend, stamp
        for phase in (0, 1):
            for half in HALVES:
                log_ratio, _ = elapsed_contrast(rows, phase, half)
                assert abs(log_ratio.exp()-D(".99")) < D("1e-55")
    print("Cadence schedule, timing gates, damage controls and quadratic contrast passed")


if __name__ == "__main__":
    self_test()
