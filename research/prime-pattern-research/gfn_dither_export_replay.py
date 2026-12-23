"""Check long-transition receipts and apply the frozen step and checkpoint prices."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal as D
from hashlib import sha256
import json

import gfn_dither_export_t4 as experiment
import gfn_dither_replay as short
from gfn_dither_results import ATTEMPTS, PLANS, price
from gfn_packed_schedule import prefix
from gfn_valuation_order import STEP, length
from mersenne_guarded_replay import RACE


MANIFESTS = {
    "high": "2fa5173dcd1b4ec9610560277d66af5816bb5ed50710ff423dccecddc0024b33",
    "low": "98cbb16c9bad338372dc95cfd57f45557dbafd27b87b1f75448f046761b212de",
}
LENGTHS = (1584, 1537)


def measurements(report):
    d = report["odd"]
    reverse = report["reverse"]
    words = experiment.words(d)
    lines = iter(report["trial"].splitlines())
    assert not report["trial_stderr"]
    assert next(lines) == f"DEVICE Tesla T4 7.5 D {d} W 3"
    start = next(lines).split()
    expected = f"START {prefix(d)>>384:08X} GMP 0 27 28 FORK DAMAGE 6 4194304"
    assert start[:10] == expected.split()
    seed, before, after, fork, draw = map(short.positive, start[10:])
    spent = seed+before+after+fork+draw
    conversion = max(seed,before,after,fork)
    rows = [[],[]]
    for block in range(2):
        for j in range(2):
            phase = j^block
            length = LENGTHS[phase]
            triples = 0 if phase else sum(x.bit_count() for x in words[33*block:33*(block+1)])
            row = next(lines).split()
            assert row[:6] == ["MATCH", str(block), str(phase), str(j^reverse), str(length), str(triples)]
            six, paired, refresh, check = map(short.positive,row[6:])
            spent += length*(six+paired)+refresh+check
            draw = max(draw,refresh)
            conversion = max(conversion,check)
            rows[phase].append((six,paired,refresh,check))
    assert next(lines) == "PASS EXPORT" and next(lines,None) is None
    assert spent <= 1000*short.positive(str(report["trial_seconds"]))
    return rows, draw, conversion


def replay(point, attempt):
    trial = experiment.configuration(point)
    runner = experiment.gfn_t4.supervisor(trial)
    base = runner.latest(RACE/("cuda-"+trial.name),attempt)
    with redirect_stdout(None):
        report = experiment.gfn_t4.inspect_run(base,runner)
    digest = sha256(json.dumps(report["source"],sort_keys=True).encode()).hexdigest()
    assert digest == MANIFESTS[point]
    rows, draw, conversion = measurements(report)
    ledger = json.loads((base/"budget.json").read_bytes())
    receipt = ledger["history"][0]
    print(point,attempt,"metered CU",ledger["metered"],"build/trial/to idle receipt seconds",
          *(round(x,3) for x in (report["build_seconds"], report["trial_seconds"],
                                receipt["released"]-receipt["started"])))
    print(report["trial"].strip())
    return rows, draw, conversion


def same_list(rates, prices, initial, draw, conversion):
    """A signed valuation bound for every original list, including shortages."""
    grid = short.grid
    mixed, plain = rates
    alpha, beta = (old-new for old,new in zip(rates,prices,strict=True))
    ratio = alpha/mixed
    minimum = initial-(grid.MIXED-length(grid.LOW))*mixed
    base_gain = alpha*short.MIN_STEPS-(alpha-beta)*grid.PLAIN
    constant = ratio*(minimum+STEP)-base_gain
    weight = grid.L*(alpha-beta+ratio*(plain-mixed))
    assert 0 < ratio < 1 and grid.PLAIN == 8*grid.L-1
    print("Per-job and valuation coefficients in s", round(constant,8),round(weight,8))
    for label,(jobs,retries,budget,reference) in PLANS.items():
        # Sum of positive valuation excesses above 3 in the whole inventory.
        allowance = 3*jobs+2_557_519
        intervals = 318*jobs+D("1.05")*retries
        fees = intervals*(683*draw+684*conversion)/1000
        saved = (ratio*budget-max(0,constant)*jobs-max(0,weight)*allowance-fees)/short.YEAR
        per_ms = intervals*684/(1000*short.YEAR)
        print(label,"same-list saved, total, %, speedup, extra ms to break even",
              *(round(x,6) for x in (saved,reference-saved,100*saved/reference,
                                    reference/(reference-saved),saved/per_ms)))


def evaluate(runs):
    with redirect_stdout(None):
        earlier = [short.replay(point,key) for point,key in ATTEMPTS.items()]
        rates = short.grid.two_term_rates()
        initial, _, _, _, _, difference, _ = short.grid.prices()
    assert difference > 0 and initial+31*short.grid.L*difference+16 < short.MAX_JOB
    previous = max(D(10),max(row[3] for run in earlier for phase in run for row in phase))
    prices = [max(short.phase_price(run[i],2,rate) for run in earlier)
              for i, rate in enumerate(rates)]
    draw = max(previous,max(run[1] for run in runs.values()))
    conversion = max(run[2] for run in runs.values())
    gate = True
    baseline = charged = D(0)
    for point,(rows,_,_) in runs.items():
        for i,(phase,rate) in enumerate(zip(rows,rates,strict=True)):
            six,paired,refresh,checks = zip(*phase,strict=True)
            old = sum(six)*LENGTHS[i]
            new = sum(paired)*LENGTHS[i]+sum(refresh)+sum(checks)
            baseline += old
            charged += new
            print(point, ("mixed","plain")[i], "charged % saving",round(100*(1-new/old),6))
            gate &= new < old
            prices[i] = max(prices[i],max(paired)/1000,rate*max(paired)/max(six),
                            rate*sum(paired)/sum(six))
    print("Overall reference and paired ms, % saved",baseline,charged,round(100*(1-charged/baseline),6))
    gain = min(old-new for old,new in zip(rates,prices,strict=True))
    print("Price mixed, plain, minimum gain, draw, conversion in ms",
          *(round(x*1000,8) for x in (*prices,gain)),draw,conversion)
    if not gate or gain <= 0:
        print("Phase gate failed")
        return False
    for label,plan in PLANS.items():
        gross, _, _, _, per_ms, limit, _ = price(plan,gain,draw)
        saved = gross-per_ms*conversion
        reference = plan[-1]
        print(label,"T4-years saved, total, %, speedup, spare ms",
              *(round(x,6) for x in (saved,reference-saved,100*saved/reference,
                                    reference/(reference-saved),limit-conversion)))
        gate &= saved > 0
    if gate and len(runs) == 2:
        same_list(rates,prices,initial,draw,conversion)
    return gate


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable receipt assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("high")
    parser.add_argument("--low")
    args = parser.parse_args()
    passed = evaluate({point:replay(point,key) for point,key in vars(args).items() if key})
    print("Positive joint price" if passed else "Keep reference price")
