"""Verify a compact-root trial and price only replicated gains at matched odds."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from hashlib import sha256
import json
import re
from statistics import mean

import gfn_retry_pool as pool
import gfn_t4
import gfn_witness_budget as budget
from gfn_bits import verified_odd
from gfn_coded_rows import PLANS, check_bounds
from gfn_compact_t4 import CASES, configuration
from gfn_prepare import L
from gfn_tail_replay import STEPS
from mersenne_guarded_replay import RACE


CLIPPED_STEPS = (131_866_246, 201_326_591)


def arm_names(key):
    if key.startswith(("signed-", "clipped-")):
        return ("paired","two","signed","signed-aligned","wide")
    if key.startswith("strip-"):
        return ("paired","two","scaled","strip-four","wide")
    if key.startswith("boundary-"):
        return ("paired","two","fused","fused-deferred","wide")
    if key.startswith("defer-"):
        return ("paired","two","deferred","deferred-sum","wide")
    if key.startswith("carry-"):
        return ("paired","two","converter","converter-deferred","wide")
    return ("paired","two","compact","compact-converter","wide")


def measurements(report, head):
    lines = iter(report["trial"].splitlines())
    odd = report["odd"]
    witness = report["witness"]
    assert next(lines) == f"DEVICE Tesla T4 7.5 D {odd} W {witness}"
    if report["calibration"].startswith("gfn-compact-strip-"):
        for name, threads, storage in (("middle",256,16384),("one",512,26624),("three",512,26624)):
            tag, label, registers, local, shared, active = next(lines).split()
            assert (tag,label) == ("STRIP",name)
            assert 0 < int(registers) <= min(128,65536//threads) and int(local) >= 0
            assert int(shared) == storage and 1 <= int(active) <= 1024//threads
            print("Strip kernel, registers, local, shared, active blocks",
                  label,registers,local,shared,active)
    if report["calibration"].startswith("gfn-compact-boundary-"):
        for multiplier in (1,witness):
            tag,scalar,registers,local,shared,active = next(lines).split()
            assert (tag,scalar) == ("BOUNDARY",str(multiplier))
            assert 0 < int(registers) <= 128 and int(local) >= 0
            assert int(shared) == 32768 and 1 <= int(active) <= 2
            print("Fused multiplier, registers, local, shared, active blocks",
                  scalar,registers,local,shared,active)
    for step in (0,27,28):
        assert next(lines) == f"MATCH {step} 1"
    assert next(lines) == "PASS GMP field parity"
    data = []
    total = D(0)
    for phase, label in enumerate(("MIXED","PLAIN")):
        rows = []
        orders = []
        for i in range(8):
            tag, index, order, bits, *fields = next(lines).split()
            assert (tag,index) == (label,str(i))
            expected = ("0132","1203","2310","3021")[i%4]
            if phase ^ (i//4) ^ report["reverse"]:
                expected = expected[::-1]
            assert order == expected
            orders.append(order)
            pattern = 0 if phase else (head >> (48*(7-i))) & ((1 << 48)-1)
            assert bits == f"{pattern:012X}"
            times = tuple(map(D,fields))
            assert len(times) == 5 and all(t.is_finite() and t > 0 for t in times)
            total += 48*sum(times)
            rows.append(times)
            step = 28+48*(phase*8+i+1)
            assert next(lines) == f"MATCH {step} {int(i in (0,3,7))}"
        for half in (orders[:4],orders[4:]):
            assert all(len(set(column)) == 4 for column in zip(*half))
            adjacent = Counter(row[i:i+2] for row in half for i in range(3))
            assert len(adjacent) == 12
        data.append(tuple(zip(*rows)))
    assert next(lines) == "PASS COMPACT" and next(lines,None) is None
    assert total/1000 <= D(str(report["trial_seconds"]))
    return data


def weighted(times, steps=STEPS):
    return sum(x*n for x,n in zip(times,steps,strict=True))/1000


def gate(data, mode, reference, names, steps=STEPS):
    required = D(".02") if reference == 0 else D(".01")
    wins = [sum(t < b for t,b in zip(phase[mode],phase[reference])) for phase in data]
    gains = []
    for start in (0,4):
        def half(which):
            return weighted((mean(phase[which][start:start+4]) for phase in data), steps)
        gains.append(1-half(mode)/half(reference))
    peak = all(max(phase[mode]) < max(phase[reference]) for phase in data)
    passed = min(wins) >= (7 if reference == 0 else 6) and min(gains) >= required and peak
    print(names[mode],"versus",names[reference],"wins",wins,
          "half savings %",[round(100*float(x),5) for x in gains],"lower peaks",peak,"pass",passed)
    return passed


def load_case(key, attempt):
    trial = configuration(key)
    runner = gfn_t4.supervisor(trial)
    folder = runner.latest(RACE/("cuda-"+trial.name),attempt)
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder,runner)
    odd,witness,_ = CASES[key]
    schedule = (folder/"source"/gfn_t4.SCHEDULE).read_text()
    assert f"constexpr unsigned witness = {witness};" in schedule and odd%witness
    head = int("".join(re.findall(r"0x([A-F0-9]+)",schedule)),16)
    value = verified_odd(odd,L)
    assert int(value >> (value.bit_length()-413)) == head
    shift = 48 if key.startswith("clipped-") else 53
    steps = CLIPPED_STEPS if shift == 48 else STEPS
    assert pow(odd << shift,L,witness) == 1
    assert (head >> 385)*witness.bit_length() < 2*(value.bit_length()+shift*L-1)
    if shift == 48:
        assert value.bit_length()-1 <= steps[0] and shift*L-1 == steps[1]
        from gfn_clipped_carry import radix
        source = folder/"source"
        assert (source/"quartet_radix.h").read_text().startswith(radix(odd))
        assert "constexpr int shift = 48;" in (source/"quartet_validate.cpp").read_text()
        assert "Integer(quartet_radix::D) << 48" in (source/"quartet_lazy_validate.cpp").read_text()
        assert (source/"gfn_signed_kernel.cuh").read_text().count(",48>(low, S(high))") == 6
    ledger = json.loads((folder/"budget.json").read_text())
    entry, = ledger["history"]
    print(key,attempt,sha256((folder/"report.json").read_bytes()).hexdigest())
    print("Lease, build, trial, meter checks, metered, estimated",
          round(entry["released"]-entry["started"],3), report["build_seconds"],
          report["trial_seconds"],len(entry.get("meter_checks",[])),ledger["metered"],
          ledger["elapsed_estimate"])
    data = measurements(report,head)
    qualified = set()
    baseline = weighted((mean(phase[0]) for phase in data), steps)
    names = arm_names(key)
    for i,name in enumerate(names):
        averages = [mean(phase[i]) for phase in data]
        peaks = [max(phase[i]) for phase in data]
        print(name,"means, peaks ms",*(round(float(x),7) for x in averages+peaks),
              "saved vs paired %",round(100*float(1-weighted(averages, steps)/baseline),5))
        if i in (1,2,3):
            paired = gate(data,i,0,names,steps)
            two = i == 1 or gate(data,i,1,names,steps)
            if paired and two:
                qualified.add(i)
    change = 1-weighted((mean(p[3]) for p in data),steps)/weighted((mean(p[2]) for p in data),steps)
    print(names[3],"versus",names[2],"saved %",round(100*float(change),5))
    return data,qualified


def calibrated(runs, key, adopted):
    """Yield phase rates for arms passing every gate on both inputs."""
    old = budget.base.archived_rates()["paired"]
    witness_three = CASES[key][1] == 3
    if key not in runs or key+"-low" not in runs:
        return
    first,second = runs[key],runs[key+"-low"]
    for mode in sorted(first[1] & second[1]):
        if witness_three and mode == 1:
            continue
        rates = [D(0),D(0)]
        for phases,_ in (first,second):
            for i,phase in enumerate(phases):
                values = phase[mode]
                rates[i] = max(rates[i],max(values)/1000)
                for reference,known in ((0,old),(1,adopted)):
                    if reference == 1 and not witness_three:
                        continue
                    control = phase[reference]
                    rates[i] = max(rates[i], known[i]*sum(values)/sum(control),
                                   known[i]*max(values)/max(control))
        yield mode, rates


def select(runs, key, adopted):
    previous = adopted if CASES[key][1] == 3 else budget.base.archived_rates()["paired"]
    original = sum(t*n for t,n in zip(previous,STEPS,strict=True))
    best = original
    for mode, rates in calibrated(runs, key, adopted):
        candidate = sum(t*n for t,n in zip(rates,STEPS,strict=True))
        print(key,arm_names(key)[mode],"conservative ms",[float(t*1000) for t in rates],
              "seconds",float(candidate),"saved %",float(100*(1-candidate/original)))
        best = min(best,candidate)
    return best


def clipped_price(runs, key):
    """Reprice only the first-pass primary at fixed screening and recovery."""
    import gfn_partial_band as band

    with redirect_stdout(None):
        prices = band.pool.receipts()
        prior = budget.two_term_rates()
    offers = list(calibrated(runs, key, prior))
    if not offers:
        print(key, "no replicated improvement")
        return
    cut = 157
    credit = band.trim.credit()*band.DROPPED+band.slope()*(band.GRID-cut)/band.GRID
    assert CLIPPED_STEPS == (band.recovery.MIXED, band.recovery.PLAIN)
    for law in band.LAWS:
        base, _, bill = band.trim.budget(prices, law)
        jobs, below, score = band.rectangle.quota(
            band.depth(cut), law, band.LIVE, extra_debit=band.pool.LOOKUP_RISK)
        assert below < band.FLOOR <= score and band.pressure(jobs) < band.pool.RISK
        mixed = band.recovery.QUOTAS[base]+(jobs-base)*band.recovery.MIXED
        plain = jobs*band.recovery.PLAIN
        original = bill(jobs, band.trim.SLOTS)-credit
        fixed = original-(mixed*prior[0]+plain*prior[1])/band.YEAR
        print(key, "jobs, score, original years", jobs, float(score), float(original))
        for mode, rates in offers:
            primary = (mixed*rates[0]+plain*rates[1])/band.YEAR
            revised = fixed+primary
            print(arm_names(key)[mode], "ms mixed/plain, years, saving %, speedup, +2% years",
                  *(float(x) for x in (1000*rates[0], 1000*rates[1], revised,
                                        100*(1-revised/original), original/revised, fixed+D("1.02")*primary)))


def price(runs):
    budget.verify_calibration()
    adopted = budget.two_term_rates()
    fast = D("1.10")*sum(t*n for t,n in zip(adopted,STEPS,strict=True))+pool.SETUP
    delta = budget.OLD-fast
    assert D("92441.45") < delta < D("92441.46")
    prior = [(slot-pool.SETUP)/D("1.10") for slot in (fast,budget.OLD)]
    candidates = [key for key in ("three","carry-three","defer-three","boundary-three","strip-three")
                  if key in runs and key+"-low" in runs]
    revised = [prior[0],select(runs,"five",adopted)]
    if any(key in runs for key in ("defer-three","boundary-three","strip-three")):
        # Isolate the impact on three at the replicated five price.
        prior[1] = revised[1]
    for key in candidates:
        revised[0] = min(revised[0],select(runs,key,adopted))
    print("Adoptable primary seconds",*map(float,revised))
    if revised == prior:
        return
    stress = [new*D("1.02") if new < old else old for old,new in zip(prior,revised)]
    # A lower actual price for the slow class could reverse the worst mix.
    for n in range(1,10):
        costs,q,s = pool.maximum(n,n//2,n,4,5,10,9)
        assert (costs,q,s) == (10*n,n,0)
    old_checks,single = check_bounds(float(fast))
    checks = {"separate":old_checks, "joint":pool.joint_nine(),
              "single":single, "pair":pool.coded_pair()}
    retry = pool.SPAN*max(budget.base.archived_rates()["paired"])+pool.SETUP
    with redirect_stdout(None):
        archive = budget.mix.Archive()
    for law,plan,premium in PLANS:
        with redirect_stdout(None):
            original = budget.replay(archive,law,plan,premium,delta)
        fixed = D(str(original))-(plan.tests*fast+premium*delta)/pool.YEAR
        for label,bounds in checks.items():
            scenarios = [pool.evaluate(plan,premium,fast,bounds,retry,False,times)
                         for times in (prior,revised,stress)]
            before,after,slower = [fixed+seconds/pool.YEAR for seconds,_,_ in scenarios]
            print(plan.prefix,law.debits,label,"max mix",*scenarios[1][1:],
                  "previous, revised, saving %, speedup, stress",
                  *(float(t) for t in (before,after,100*(1-after/before),before/after,slower)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    parser = ArgumentParser()
    for name in CASES:
        parser.add_argument("--"+name)
    args = vars(parser.parse_args())
    with localcontext() as context:
        context.prec = 55
        results = {key:load_case(key,args[key.replace("-","_")]) for key in CASES
                   if args[key.replace("-","_")]}
        if not results:
            parser.error("provide an attempt identifier for at least one trial")
        for key in ("signed-three", "clipped-three"):
            if key in results and key+"-low" in results:
                clipped_price(results, key)
        if any(key+"-low" in results and not key.startswith(("signed-", "clipped-")) for key in results):
            price(results)
