"""Stress the incumbent implementation against newer paired and six-field timings."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext

import gfn_scalar_transition_replay as trial


PILOT = "732c55c4cb0e4203ba0c8e16aab8c7d6"
SCALAR = "9088c2d987574f7f8d657ca80e4eeea1"


def incumbent(archive, name):
    # Reread only the checked report after each protocol verifies its receipt.
    from hashlib import sha256
    import json

    folder = trial.pilot.RACE/("cuda-"+name)/archive
    path = folder/"report.json"
    receipt, = json.loads((folder/"budget.json").read_bytes())["history"]
    body = path.read_bytes()
    assert sha256(body).hexdigest()==receipt["report_sha256"]
    phases = [[],[]]
    for line in json.loads(body)["trial"].splitlines():
        if line.startswith("MATCH "):
            fields = line.split()
            phase = int(fields[2])
            length = int(fields[4])
            six,paired = map(D,fields[6:8])
            phases[phase].append((length,six,paired))
    assert [sum(row[0] for row in rows) for rows in phases]==[1584,1537]
    return phases


def timing_order():
    """Replay the older crossover in which each engine sometimes ran first."""
    export = trial.budget.policy.trial
    totals = [[], []]
    for point, key in trial.budget.PROTECTED.items():
        with redirect_stdout(None):
            phases, _, _ = export.replay(point, key)
        for phase, rows in enumerate(phases):
            length = export.LENGTHS[phase]
            for block, (six, paired, refresh, check) in enumerate(rows):
                paired_first = phase ^ block ^ (point == "low")
                totals[paired_first].append((length*six, length*paired+refresh+check))
    for label, rows in zip(("six first", "paired first"), totals, strict=True):
        assert len(rows) == 4
        before, after = zip(*rows, strict=True)
        print(label, "wins and savings including actual boundary fees %",
              sum(y < x for x, y in rows), round(100*(1-sum(after)/sum(before)), 8))


def matched_peaks(jobs, six, paired, adverse, draw, export):
    """Use the same full phase allowances for each implementation, replacing old rates."""
    policy = trial.budget.policy
    grid = policy.grid
    retries, slow = policy.recovery.capacities(jobs, policy.recovery.PAIRED)
    screen_credit = trial.joint.population()[-1]
    with redirect_stdout(None):
        initial, retry, fixed, _, primary, _, _ = grid.prices()
        old_mixed, old_plain = policy.prices.archived_rates()["paired"]
    # Retain the exact non-primary and non-arithmetic portions of both allowances.
    shared = policy.prices.invoice(jobs, jobs*(initial-primary), retry, fixed)
    retry_steps = D("1.05")*grid.SPAN
    old_retry = retry_steps*((retries-slow)*old_mixed+slow*old_plain)
    shared -= old_retry/grid.YEAR + screen_credit + trial.window_credit()
    boundary = (318*jobs+D("1.05")*retries)*(683*draw+684*export)/(1000*grid.YEAR)

    def arithmetic(rates):
        mixed, plain = rates
        # Moving a step from mixed to plain cannot increase either bill.
        assert mixed >= plain > 0
        initial_steps = jobs*(grid.MIXED*mixed+grid.PLAIN*plain)
        return (initial_steps+retry_steps*retries*mixed)/grid.YEAR

    control = shared+arithmetic(six)
    for name, rates in (("absolute peaks", paired), ("worst block ratios", adverse)):
        variable = arithmetic(rates)
        total = shared+variable+boundary
        saved = control-total
        print(name, "six, paired, saved, %, speedup, paired rate headroom %",
              *(round(x, 8) for x in (control, total, saved, 100*saved/control,
                                      control/total, 100*saved/variable)))


def stress():
    grid = trial.budget.policy.grid
    recovery = trial.budget.policy.recovery
    rates, previous, draw, export = trial.budget.prior()
    with redirect_stdout(None):
        _, early_draw, early_export = trial.pilot.replay("high",PILOT)
        _, _, recent_draw, recent_export = trial.replay("high",SCALAR)
    draws = max(draw,early_draw,recent_draw)
    conversions = max(export,early_export,recent_export)
    relative = list(previous)
    absolute = list(previous)
    six_peaks = [D(0), D(0)]
    paired_peaks = [D(0), D(0)]
    worst = [D(0), D(0)]
    for name, key in (("gfn-columns-high",PILOT), ("gfn-scalar-transition-high",SCALAR)):
        for i, rows in enumerate(incumbent(key,name)):
            old = sum(length*six for length,six,_ in rows)
            new = sum(length*paired for length,_,paired in rows)
            peak = max(row[2] for row in rows)
            ratio = peak/max(row[1] for row in rows)
            six_peaks[i] = max(six_peaks[i], max(row[1] for row in rows)/1000)
            paired_peaks[i] = max(paired_peaks[i], peak/1000)
            worst[i] = max(worst[i], max(paired/six for _, six, paired in rows))
            relative[i] = max(relative[i],rates[i]*new/old,rates[i]*ratio)
            absolute[i] = max(absolute[i],relative[i],peak/1000)
            print(name,i,"mean and peak ratios",round(new/old,10),round(ratio,10))
    print("Prior, normalized and peak step prices ms",
          *(round(v*1000,9) for v in (*previous,*relative,*absolute)))
    assert all(p<r for p,r in zip(relative,rates,strict=True))
    adverse = [r*w for r, w in zip(six_peaks, worst, strict=True)]
    assert all(p <= a for p, a in zip(paired_peaks, adverse, strict=True))
    print("Six, paired and worst relative prices ms",
          *(round(v*1000, 9) for v in (*six_peaks, *paired_peaks, *adverse)))
    timing_order()
    credit = trial.window_credit()
    joint = trial.joint
    normalized = joint.invoice(relative,draws,conversions)
    fee_only = joint.invoice(previous,draws,conversions)
    dm,dp = [x-y for x,y in zip(absolute,previous,strict=True)]
    assert dm>=dp>=0
    # Valuation a trades a*L mixed steps for the same number of plain
    # steps. Dropping the order divisor and setting a=0 maximize this delta.
    extra_job = grid.MIXED*dm+grid.PLAIN*dp
    for label,(jobs,baseline),(n,fees),(nrel,norm) in zip(
            ("nominal","99%"),joint.reference(),fee_only,normalized,strict=True):
        assert jobs==n
        retries,_ = recovery.capacities(n,recovery.PAIRED)
        intervals = 318*n+D("1.05")*retries
        delta = intervals*(683*(draws-draw)+684*(conversions-export))/(1000*grid.YEAR)
        assert abs(fees-baseline-delta)<D("1e-40")
        peak = fees+jobs*extra_job/grid.YEAR
        charged = peak+D("1.05")*retries*grid.SPAN*dm/grid.YEAR
        print(label, "jobs, normalized jobs, retries",jobs,nrel,retries)
        print("Windowed prior, updated fees, normalized rates, peak primary, plus all retries",
              *(round(t-credit,8) for t in (baseline,fees,norm,peak,charged)))
        matched_peaks(jobs, six_peaks, paired_peaks, adverse, draws, conversions)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all cost checks")
    with localcontext() as context:
        context.prec = 60
        stress()
