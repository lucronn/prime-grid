"""Check a dither trial receipt and compute the remaining transition-time margin."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal as D
from hashlib import sha256
import json

import gfn_dither_t4 as trial
import gfn_doubled_order as grid
from gfn_bases import YEAR
from gfn_packed_schedule import prefix


MANIFESTS = {
    "high": "a44e11cfa81fc53748be95cabcb2c9fa0b6df319a78c057386bc4a061100612d",
    "low": "e7e5321e8355227e1c9a7f37777807de3b07bfa0aaae9f4dbc5477719eb79272",
}
# Height model. Round initial budgets down by one second for savings calculations.
BUDGETS = {
    "nominal": (1_659_085,3_300_787,3_346_055_708_688),
    "stress": (1_675_855,3_334_113,3_379_926_698_945),
}
MIN_STEPS = 332_192_650
MAX_JOB = 2_100_000


def positive(word):
    value = D(word)
    if not value.is_finite() or value <= 0:
        raise ValueError("expected positive finite event time")
    return value


def measurements(report):
    d = report["odd"]
    reverse = report["reverse"]
    bits = prefix(d)
    first = bits>>384
    lines = iter(report["trial"].splitlines())
    assert not report["trial_stderr"]
    assert next(lines) == f"DEVICE Tesla T4 7.5 D {d} W 3"
    for paired in (0,1):
        for a in (1,3):
            tag,arm,scale,regs,local,shared,blocks = next(lines).split()
            assert (tag,int(arm),int(scale)) == ("KERNEL",paired,a)
            assert 0<int(regs)<=255 and int(local)>=0 and int(shared)==16384 and 0<int(blocks)<=4
    start,one,two = next(lines).rsplit(" ",2)
    assert start == f"START {first:08X} GMP 0 27 28 FIELD PARITY CARRY {3 if first&1 else 1}"
    timed = 8*(positive(one)+positive(two))
    samples = [[],[]]
    for block in range(8):
        for j in range(2):
            phase = j^(block&1)^reverse
            order = ("0132","1203","2310","3021")[block%4]
            if int(block>=4)^phase^reverse:
                order = order[::-1]
            word = 0 if phase else (bits>>(336-48*block))&((1<<48)-1)
            fields = next(lines).split()
            assert fields[:5] == ["MATCH",str(block),str(phase),order,f"{word:012X}"]
            draw,refresh,six,dense,paired,wide = map(positive,fields[5:])
            timed += draw+refresh+48*(six+dense+paired+wide)
            samples[phase].append((six,dense,paired,draw+refresh))
    assert next(lines) == "PASS DITHER" and next(lines,None) is None
    assert timed <= 1000*positive(str(report["trial_seconds"]))
    return samples


def replay(point, attempt):
    from mersenne_guarded_replay import RACE

    config = trial.configuration(point)
    runner = trial.gfn_t4.supervisor(config)
    folder = runner.latest(RACE/("cuda-"+config.name),attempt)
    with redirect_stdout(None):
        report = trial.gfn_t4.inspect_run(folder,runner)
    digest = sha256(json.dumps(report["source"],sort_keys=True).encode()).hexdigest()
    assert digest == MANIFESTS[point]
    samples = measurements(report)
    ledger = json.loads((folder/"budget.json").read_bytes())
    print(point,attempt,"CU metered",ledger["metered"],"build and run seconds",
          report["build_seconds"],report["trial_seconds"])
    for line in report["trial"].splitlines():
        if line.startswith(("KERNEL ","START ")):
            print(line)
    return samples


def phase_price(phase, arm, rate):
    # Seconds per step. Test both halves and the absolute peak.
    six = [row[0] for row in phase]
    new = [row[arm] for row in phase]
    ratios = [sum(new[i:i+4])/sum(six[i:i+4]) for i in (0,4)]
    return max(max(new)/1000,rate*max(new)/max(six),rate*max(ratios))


def margin(budget, gain, boundary):
    """Reserve the old proof and retry costs. Charge every allowed refresh."""
    jobs,retries,initial = budget
    count = (318*jobs+retries)*683
    saved = initial*MIN_STEPS*gain/MAX_JOB
    return 1000*saved/count,(saved-count*boundary/1000)/YEAR


def evaluate(runs):
    with redirect_stdout(None):
        initial,_,_,_,_,difference,_ = grid.prices()
        adopted = grid.two_term_rates()
    assert initial+31*grid.L*difference+16 < MAX_JOB and difference>0
    if not runs:
        for percent in (1,3,5,7):
            gain = min(adopted)*percent/100
            limit,years = margin(BUDGETS["nominal"],gain,D(10))
            print("Conditional reduction %, ms available per boundary, years saved at 10 ms",
                  percent,round(limit,4),round(years,2))
        return
    fee = max(D(10),max(row[3] for run in runs for phase in run for row in phase))
    for arm,name in ((1,"dense"),(2,"paired")):
        prices = [max(phase_price(run[j],arm,rate) for run in runs)
                  for j,rate in enumerate(adopted)]
        gain = min(old-new for old,new in zip(adopted,prices,strict=True))
        print(name,"mixed/plain ms",*(round(x*1000,7) for x in prices),"refresh fee ms",fee)
        if gain<=0:
            print("Phase timing gate failed")
            continue
        for label,budget in BUDGETS.items():
            limit,years = margin(budget,gain,fee)
            print(label,"break-even ms including checks, spare ms, conditional T4-years saved",
                  round(limit,5),round(limit-fee,5),round(years,2))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable receipt assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("high",nargs="?")
    parser.add_argument("--low")
    args = parser.parse_args()
    if args.low and not args.high:
        parser.error("supply the high trial before the low trial")
    evaluate([replay(point,key) for point,key in vars(args).items() if key])
