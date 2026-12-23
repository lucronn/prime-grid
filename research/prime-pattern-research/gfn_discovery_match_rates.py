"""Matched sustained T4 pricing for the incumbent V and parity R schedules."""

from contextlib import redirect_stdout
from dataclasses import dataclass, replace
from decimal import Decimal as D, ROUND_CEILING, localcontext
from functools import cache

from flint import ctx

import gfn_discovery_parity_rates as parity
import gfn_skip_slope_price as exact
from gfn_aligned_price import PRICES
from gfn_discovery_oracle_cap import TERMS
from gfn_discovery_survival import extra, final, grants, shared
from gfn_ring_chain_replay import Slice, total


PAIRED = PRICES[1][1:]
V_RATES = shared.RATES


@dataclass(frozen=True)
class Incumbent:
    jobs: int
    retries: int
    bills: tuple
    other: D
    missing: int

    def years(self, mixed, plain):
        """Reprice all retained-length, valuation, check and slow-retry vertices."""
        serial = exact.years(self.bills, (mixed, plain, *exact.REFERENCE[2:]))
        # Keep the archived mode switch and its certified missing-grant event.
        # Only the value of omitted steps and the fast-grant refund change.
        credit = grants.CREDIT*min(mixed, plain)/V_RATES[0]
        refund = exact.dispatch.SETUP+grants.price.PREMIUM*grants.price.SPAN*mixed/1000
        drop = credit-grants.FEE
        assert refund > drop
        # Before permanent stop each missing grant increases the debit by
        # at most max(drop, 0), which the ordinary grant refund covers.
        split = self.retries-grants.UNSPLIT if drop >= 0 else self.retries
        active = grants.A*(self.jobs-grants.EARLIEST)+grants.FEE*split
        active -= credit*(split-grants.EXCLUDED)
        # At a stop, at most retries-missing grants have been consumed.
        # Repay any excess in the original controller's short-attempt credit.
        stopped = grants.LIMIT+grants.OVERSHOOT-self.missing*refund
        stopped += max(0, grants.CREDIT-credit)*(self.retries-self.missing-grants.EXCLUDED)
        amount = D(serial.numerator)/serial.denominator
        return amount+self.other+max(active, stopped)/grants.YEAR


def incumbents(cases):
    """Recover the balanced shift-four schedules and both published prices."""
    bill = replace(shared.tariff(4, shared.carry.prices()), screen=shared.SCREEN)
    screen = extra.tariff()[0]
    groups = [final.limits(n) for n in extra.OLD_VAL]
    result = []
    for case, (jobs, score, cap, width) in zip(cases, TERMS, strict=True):
        (retries, slow), _ = final.checkpoints(jobs)
        high = final.wave.upper_blocks(jobs, groups)
        plan = shared.Campaign(case.density, jobs, jobs, retries, D(score), width, 3*jobs, high, bill)
        bills = tuple(exact.envelopes(plan, slow))
        scaled = jobs*grants.JOB+retries*grants.RETRY+grants.TERMINAL
        saving = -grants.extra(jobs-grants.EARLIEST, retries-grants.UNSPLIT)
        needed = (grants.LIMIT+grants.OVERSHOOT+saving)/grants.FLOOR
        missing = int(needed.to_integral_value(rounding=ROUND_CEILING))
        assert 0 < missing < retries-grants.EXCLUDED
        other = screen+7*final.DAY+scaled/grants.YEAR
        v = Incumbent(jobs, retries, bills, other, missing)
        assert round(v.years(*V_RATES), 6) == D(cap) == case.cap
        result.append(v)
    assert [v.missing for v in result] == [359_567, 362_697]
    return tuple(result)


@cache
def inputs():
    with localcontext() as decimal, ctx.workprec(224), redirect_stdout(None):
        decimal.prec = 60
        phases, cases, hist = parity.inputs()
        return phases, cases, hist, incumbents(cases)


def transfer(rows, phase):
    """Use the faster duplicate per slice, then half means and within-half peaks."""
    i = "MP".index(phase)
    steps = 33-i
    rounds = []
    for cycle in range(14, 20):
        group = [row for row in rows if row.phase == phase and row.cycle == cycle]
        if len(group) != 12 or any(row.steps != steps for row in group):
            raise ValueError("expected twelve full slices per scored phase and cycle")
        for row in group:
            if not all(row.times[a].is_finite() and row.times[a] > 0 for a in "PQVR"):
                raise ValueError("elapsed times must be finite and positive")
        fast = sum(min(row.times["P"], row.times["Q"]) for row in group)
        rounds.append(tuple(t/(12*steps) for t in (fast, total(group, "V"), total(group, "R"))))
    samples = []
    for half in (rounds[:3], rounds[3:]):
        columns = tuple(zip(*half, strict=True))
        samples.append(tuple(sum(c)/3 for c in columns))
        samples.append(tuple(map(max, columns)))
    _, mean_v, mean_r = (sum(c)/6 for c in zip(*rounds, strict=True))
    peak_f, peak_v, peak_r = map(max, zip(*rounds, strict=True))
    paired = max(PAIRED[i], peak_f)
    v_paired = max(peak_v, paired*max(v/f for f, v, r in samples))
    r_paired = max(peak_r, paired*max(r/f for f, v, r in samples))
    anchor = max(V_RATES[i], peak_v)
    direct = anchor*max(r/v for f, v, r in samples)
    print(phase, "ms/step F anchor, V/F, R/F, R/V transfers",
          *(round(x, 12) for x in (paired, v_paired, r_paired, direct)))
    # Each comparison uses one clock calibration for both engines.
    return (mean_v, mean_r), (peak_v, peak_r), (v_paired, r_paired), (anchor, direct)


def summaries(rows):
    mixed, plain = (transfer(rows, phase) for phase in "MP")
    names = ("mean", "absolute peak", "paired transfer", "V transfer")
    for label, m, p in zip(names, mixed, plain, strict=True):
        v_rates, r_rates = zip(m, p, strict=True)
        yield label, v_rates, r_rates


def price(data, label, v_rates, r_rates):
    phases, cases, hist, controls = data
    print(label, "V and R mixed, plain ms/step", *(round(x, 12) for x in (*v_rates, *r_rates)))
    unit, d = parity.largest(phases, *r_rates)
    passed = True
    for case, v in zip(cases, controls, strict=True):
        matched = v.years(*v_rates)
        target = min(case.cap, matched)
        base, stress, integration = parity.fees(case)
        pilot = case.arithmetic(case.jobs*unit, *r_rates)+stress
        work = case.arithmetic(parity.expensive(hist, case.jobs, *r_rates), *r_rates)
        full = work+integration
        passed &= max(pilot, full) < target
        print("Density", case.density, "d", d, "T4-years historical, matched V, R nominal, pilot, integration",
              *(round(x, 6) for x in (case.cap, matched, work+base, pilot, full)))
        print("Integration saved years, %, speedup vs matched V, margin to stricter gate",
              *(round(x, 9) for x in (matched-full, 100*(1-full/matched), matched/full,
                                     target-max(pilot, full))))
    return passed


def score(rows: list[Slice]) -> bool:
    """Cost gate only. The receipt verifier owns timing, order and correctness checks."""
    if not __debug__:
        raise RuntimeError("enable all pricing and quota assertions")
    if len(rows) != 144:
        raise ValueError("expected six scored cycles of 24 slices")
    with localcontext() as decimal:
        decimal.prec = 60
        data = inputs()
        passed = True
        for label, v_rates, r_rates in summaries(rows):
            passed &= price(data, label, v_rates, r_rates)
    print("Matched cost gate for replication", passed)
    return passed


def fixture(v_rates, r_rates, paired=PAIRED):
    rows = []
    for cycle in range(14, 20):
        for i, phase in enumerate("MP"):
            steps = 33-i
            for part in range(12):
                p, q = paired[i], paired[i]+D(".01")
                if part % 2:
                    p, q = q, p
                values = (p, q, v_rates[i], r_rates[i])
                times = {a: x*steps for a, x in zip("PQVR", values, strict=True)}
                rows.append(Slice(cycle, phase, "PQVR", steps, times))
    return rows


def self_test():
    print("Synthetic timings only")
    baseline = fixture(V_RATES, V_RATES)
    assert not score(baseline)
    faster = tuple(rate*D(".95") for rate in V_RATES)
    assert score(fixture(V_RATES, faster))
    with redirect_stdout(None):
        # A raw historical win can still lose after repricing the faster device.
        false_win = fixture((D("6.10"), D("6.05")), (D("6.00"), D("5.95")))
        assert not score(false_win)
        # Faster controls erase an apparent R improvement in the transfer.
        adjusted = fixture(V_RATES, faster, tuple(x*D(".95") for x in PAIRED))
        for i, phase in enumerate("MP"):
            assert abs(transfer(adjusted, phase)[2][1]-V_RATES[i]) < D("1e-24")
        assert not score(adjusted)
        # Both competitive paths speed up together. A second 5% R
        # reduction must survive both calibrations at their own V prices.
        matched = fixture(faster, tuple(rate*D(".95") for rate in faster))
        assert score(matched)
        for phase in "MP":
            paired, direct = transfer(matched, phase)[2:]
            assert paired[0] == direct[1] and paired[1]/paired[0] == direct[1]/direct[0] == D(".95")
        # The direct V reference catches a weak half even when R/F is flat.
        weak = fixture(V_RATES, faster)
        for row in weak:
            if row.cycle < 17:
                row.times["V"] *= D(".985")
        for i, phase in enumerate("MP"):
            assert abs(transfer(weak, phase)[3][1]-faster[i]/D(".985")) < D("1e-24")
        assert not score(weak)
        # Reverse the order of phase costs. The expensive multiplier and the
        # phase charged on a retry both change.
        swapped = (D("6.20"), D("6.10"))
        phases, _, _, _ = inputs()
        assert parity.largest(phases, *V_RATES)[1] == 544
        assert parity.largest(phases, *swapped)[1] == 538
        assert score(fixture(V_RATES, swapped))
        # An isolated late round survives aggregation into the peak gate.
        late = fixture(V_RATES, faster)
        for row in late:
            if row.cycle == 19 and row.phase == "M":
                row.times["R"] = row.steps*V_RATES[0]
        assert not score(late)
    print("Baseline, speed gain, shared calibration, three false wins, phase reversal and late peak checked")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all synthetic checks")
    with localcontext() as context:
        context.prec = 60
        self_test()
