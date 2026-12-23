"""Replay one or both free T4 wave trials and compute matched campaign sensitivities."""

from argparse import ArgumentParser
from collections import defaultdict
from contextlib import redirect_stdout
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from hashlib import sha256
import json

from flint import ctx

import gfn_progression_replay as reference
import gfn_progression_t4 as original
import gfn_t4
from gfn_wave_t4 import configuration, windows, BANDS, WIDTH
from gfn_wave_confirm import Confirmation
from mersenne_guarded_replay import RACE


# Independently generated from all prime positions in the two shallow bands.
TRANSFER = ("TRANSFER 45 128392 e71fa3d5238deea9", "TRANSFER 46 126496 e474c1de137d42d6")
KERNELS = (("gate", 256, 17412), ("inverse", 256, 17412), ("join", 416, 30080),
           ("wave", 416, 30080), ("transfer", 416, 30080))


@dataclass(frozen=True)
class Result:
    setup: D
    incremental: D
    worst_ratio: D
    adverse_ratio: D
    reference_peak: D
    worst_seconds: D
    passed: bool


def receipt(run, attempt):
    trial = Confirmation if run else configuration(0)
    runner = gfn_t4.supervisor(trial)
    folder = runner.latest(RACE/("cuda-"+trial.name), attempt)
    ledger = json.loads((folder/"budget.json").read_bytes())
    entry, = ledger["history"]
    assert entry["zero_balance"] and ledger["metered"] == 0
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
        sources = trial.payload()
    assert report["source"] == {k: sha256(v.encode()).hexdigest() for k,v in sources.items()}
    assert not report["trial_stderr"]
    print("Attempt, report digest", folder.name, entry["report_sha256"])
    print("Build, trial, received, released, checks, estimate, billed",
          report["build_seconds"], report["trial_seconds"], entry["received"]-entry["started"],
          entry["released"]-entry["started"], len(entry["meter_checks"]),
          ledger["elapsed_estimate"], ledger["metered"])
    return report


def verify(run, report):
    lines = iter(report["trial"].splitlines())
    assert next(lines) == "DEVICE Tesla T4 7.5"
    for name, size, shared in KERNELS:
        row = next(lines)
        print(row)
        label, kernel, n, regs, local, memory, active = row.split()
        assert (label, kernel, int(n)) == ("KERNEL", name, size)
        assert shared <= int(memory) < shared+128 and int(local) == 0
        registers = size*((int(regs)+7)//8*8)
        assert 0 < int(active) <= min(1024//size, 65536//int(memory), 65536//registers)
    label, startup, extra = next(lines).split()
    assert label == "SETUP" and min(D(startup), D(extra)) > 0
    elapsed = D(startup)+D(extra)
    print("Common and incremental setup", startup, extra)

    def passes(arm):
        label, mode, masked, joined, digest = next(lines).split()
        assert label == "PASSES" and int(mode) == arm and len(digest) == 16
        assert 0 <= int(joined) <= int(masked) <= WIDTH
        return int(masked), int(joined), digest

    with redirect_stdout(None):
        left, right = (a[0] for a in original.axes())
    planted = 0
    for b, fixture in zip(BANDS, original.fixtures(right[0])):
        expected, minimum = reference.audit(b, fixture, left, right)
        masked, joined, fingerprint = expected.split()[3:6]
        for arm in (0, 1):
            output = next(lines)
            prefix, checks, count = output.rsplit(" ", 2)
            assert prefix == expected and int(checks) >= minimum and count == "2"
            assert passes(arm) == (int(masked), int(joined), fingerprint)
            if not arm:
                control = output
            else:
                assert output == control
        planted += 2
    assert planted == 24
    for anchor in TRANSFER:
        assert next(lines) == anchor
        baseline = passes(0)
        assert next(lines) == anchor and passes(1) == baseline
        print(anchor, *baseline)

    def timed(b, start, arm):
        nonlocal elapsed
        row = next(lines)
        hits = set()
        while row.startswith("HIT "):
            k, i, j = map(int, row.split()[1:])
            assert start <= k < start+WIDTH and 0 <= i < len(left) and 0 <= j < len(right)
            q = (k << 24)+1
            assert (k,i,j) not in hits and pow(16*left[i]*right[j], 1 << 23, q) == q-1
            hits.add((k,i,j))
            row = next(lines)
        label, bits, position, length, kept, joined, checks, n, interval = row.split()
        assert (label, int(bits), int(position), int(length)) == ("WINDOW", b, start, WIDTH)
        mask, count, fingerprint = passes(arm)
        assert (int(kept), int(joined)) == (mask, count)
        assert count*len(left)*len(right) >= int(checks) >= int(n) == len(hits)
        duration = D(interval)
        assert duration.is_finite() and duration > 0
        elapsed += duration
        return (mask, count, int(checks), len(hits), fingerprint, hits), duration

    warm = [timed(83, 13 << 55, arm) for arm in (0, 1)]
    assert warm[0][0] == warm[1][0]
    print("Warmup seconds", warm[0][1], warm[1][1])
    totals = defaultdict(lambda: [D(0), D(0)])
    counts = [0]*4
    peaks = [D(0), D(0)]
    adverse = D(0)
    wins = 0
    for index, (b, start, first) in enumerate(windows(run)):
        interval = [[], []]
        for slot, arm in enumerate((first, 1-first, 1-first, first)):
            outcome, duration = timed(b, start, arm)
            if slot == 0:
                expected = outcome
                counts = [x+y for x,y in zip(counts, outcome[:4], strict=True)]
                if index == 0:
                    masked, accepted = reference.gate(start, WIDTH)
                    assert outcome[:2] == (masked, len(accepted))
                    assert reference.fingerprint(accepted) == outcome[4]
            else:
                assert outcome == expected
            if slot % 2 == 0:
                prior = duration
            else:
                wins += (duration < prior if arm else duration > prior)
            peaks[arm] = max(peaks[arm], duration)
            interval[arm].append(duration)
            for label in ("all", "width"+str(b), "half"+str(index//8),
                          "first"+str(arm ^ (slot % 2))):
                totals[label][arm] += duration
        adverse = max(adverse, max(interval[1])/min(interval[0]))
    label, wall = next(lines).split()
    assert label == "WALL" and elapsed <= D(wall) <= D(str(report["trial_seconds"]))
    assert next(lines) == configuration(run).success and next(lines, None) is None
    print("Distinct raw, mask, joins, checks, hits, paired wins", 16*WIDTH, *counts, wins)
    print("Scored peaks in seconds", *peaks)
    ratios = {}
    for key, (before, after) in sorted(totals.items()):
        ratios[key] = after/before
        print(key, before, after, "saving %", round(100*(1-ratios[key]), 7))
    assert len(ratios) == 17
    worst = max(ratios.values())
    print("Limiting group, ratio, adverse repeated ratio", max(ratios, key=ratios.get),
          round(worst, 10), round(adverse, 10))
    return Result(D(startup)+D(extra), D(extra), worst, adverse, peaks[0], peaks[1],
                  ratios["all"] <= D(".90") and worst < 1)


def costs(results):
    import gfn_joint_exposure as exposure
    import gfn_ring_sustained_replay as sustained

    with redirect_stdout(None), ctx.workprec(192):
        plans = exposure.study()
        prior = sustained.previous()
        runs = [sustained.parser.replay("four", "cfb64521e0dc4b78b0b6d2611cf66051"),
                sustained.parser.replay("one", "0c386b95c9004fcab689690c705d7445")]
        rates, draw, export = sustained.cross.prices(runs, prior)
    raw = (5 << 57)-(1 << 48)
    batches, residual = divmod(raw, 64*WIDTH)
    assert residual == 0
    year = D(exposure.campaign.YEAR)
    old = exposure.campaign.paired.WORST
    base = D("1.25")*raw*old/year
    charge = (86400+batches*max(x.setup for x in results))/year
    incremental = (86400+batches*max(x.incremental for x in results))/year
    relative = max(x.worst_ratio for x in results)
    absolute = max(x.worst_seconds for x in results)/(WIDTH*old)
    adverse = max(x.adverse_ratio for x in results)
    measured_control = max(x.reference_peak for x in results)/(WIDTH*old)
    print("Raw, batches, original high screen, full / incremental setup with day", raw, batches,
          round(base, 9), round(charge, 9), round(incremental, 9))
    passed = True
    for method, control, ratio in (("matched", D(1), relative), ("peak", D(1), absolute),
                                   ("adverse", D(1), adverse),
                                   ("paired peaks", measured_control, absolute)):
        saved = base*(control-ratio)-charge
        print(method, "high screen incl. setup and day, saved years",
              round(base*ratio+charge, 9), round(saved, 9))
        for case, extra in plans:
            bill = case.price(*rates[sustained.V], draw, export)
            assert abs(bill.screen+extra-base-D("58.675")-3*86400/year) < D("1e-35")
            cost = bill.total+extra+base*(control-1)
            revised = cost-saved
            print(case.density, case.jobs, round(case.score, 15), "old, new, saved %, speedup",
                  *(round(v, 9) for v in (cost, revised, 100*saved/cost, cost/revised)))
            if method in ("matched", "peak"):
                passed &= saved >= cost/1000
    print("Matched cost gates", passed)
    return passed


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable receipt verification")
    parser = ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("first")
    parser.add_argument("--second")
    args = parser.parse_args()
    with localcontext() as context:
        context.prec = 60
        initial = verify(0, receipt(0, args.first))
        print("Initial qualifies for replication", initial.passed)
        if args.second:
            assert initial.passed and args.second != args.first
            repeat = verify(1, receipt(1, args.second))
            print("Replication passed", repeat.passed)
            if repeat.passed:
                costs([initial, repeat])
