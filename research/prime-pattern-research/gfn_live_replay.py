"""Offline verification of the full-width streaming trial and joint row charges."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from math import fsum, isfinite
import re

import gfn_guarantee as recovery
from gfn_bits import verified_odd
from gfn_checks import lengths
from gfn_joint_rows import BLOCK, DIRECT, MIXED, ROWS, TOTAL, joint, joint_cost, plan, price
from gfn_live_t4 import Trial
from gfn_prepare import D, L, prefix, schedule
from gfn_t4 import inspect_run, supervisor
from mersenne_guarded_replay import RACE


def inputs(folder):
    assert (folder/"quartet_schedule.h").read_text() == schedule()
    text = (folder/"gfn_live.cu").read_text()

    def words(name):
        body = text.split(name+" = {")[1].split("}")[0]
        return list(map(int, re.findall(r"\d+", body)))

    odd = verified_odd(D, L)
    assert odd.bit_length() == MIXED+1 and odd >> (MIXED-412) == prefix()
    values = words("expected[]")
    assert values == [int(odd[MIXED-28-16*(j+1):MIXED-28-16*j]) for j in range(20)]
    assert words("cached_width[direct]") == [plan(16,k,16+4*k)[0] for k in range(5)]
    for mod in (1000000007, 1000000403):
        x = pow(3, prefix() >> 384, mod)
        for batch in range(4):
            seed = x
            chunks = values[batch*5:batch*5+5]
            for fault in ([True, False] if batch == 0 else [False]):
                x = seed
                samples = []
                for i, c in enumerate(chunks):
                    x = pow(x, 1 << 16, mod)*pow(3, c ^ int(fault and i >= 3), mod) % mod
                    samples.append(x)
                mask = 0
                for k in range(ROWS):
                    acc = 1
                    for sample in samples[:-1]:
                        acc = pow(acc, 1 << k, mod)*sample % mod
                    correction = sum(v << (k*(4-i)) for i, v in enumerate(chunks))
                    assert correction.bit_length() < 64
                    left = x if k < DIRECT else x*pow(acc, 1 << k, mod) % mod
                    right = joint(acc, seed, k, 16+4*k, 16, correction, mod, k < DIRECT)
                    mask |= int(left != right) << k
                assert mask == (510 if fault else 0)
            assert x == pow(3, int(odd >> (MIXED-28-80*(batch+1))), mod)


def timings(report):
    lines = iter(report["trial"].splitlines())
    assert next(lines) == "DEVICE Tesla T4 7.5 D 90999989"
    assert next(lines) == "PASS transfer bit order"
    assert next(lines) == "PASS seed 28"
    data = [[], []]
    for i in range(4):
        for order in range(2):
            arm = order ^ (i & 1)
            key, batch, mode, *fields = next(lines).split()
            assert key == "INTERVAL" and (int(batch),int(mode)) == (i,arm)
            times = list(map(float, fields))
            assert len(times) == 5 and all(isfinite(t) and t > 0 for t in times)
            primary, accumulation, finish, disk, total = times
            assert fsum(times[:4]) <= total+3e-9
            data[arm].append([primary, accumulation, finish, accumulation+finish, disk, total])
        if i == 0:
            key, mask, failure, replay = next(lines).split()
            assert key == "RECOVERY" and mask == "510"
            fault, restore = float(failure), float(replay)
            assert min(fault,restore) > 0 and isfinite(fault+restore)
    assert next(lines) == "PASS GMP" and next(lines) == Trial.success and next(lines, None) is None
    assert fault+restore+fsum(row[-1] for arm in data for row in arm) <= report["trial_seconds"]
    labels = ("primary", "accumulation", "finish", "checking", "disk", "complete")
    gates = {}
    # In the first trial the first arm of each pair waited for the
    # independent reference during seed widening. Remove every unassigned
    # second from the baseline alone for a lower bound on the saving.
    def subtotal(row):
        return row[0]+row[3]+row[4]

    for i, arm in enumerate(data):
        print("Unassigned seconds", i, [round(r[-1]-subtotal(r),6) for r in arm])
    pessimistic = fsum(r[-1] for r in data[1])/fsum(map(subtotal,data[0]))
    wins = sum(b[-1] < subtotal(a) for a,b in zip(*data))
    print("Worst-case complete saved %, wins",100*(1-pessimistic),wins)
    assert wins >= 3 and pessimistic <= .95
    for label, old, new in zip(labels, zip(*data[0]), zip(*data[1]), strict=True):
        wins = sum(a < b for a, b in zip(new, old))
        ratio = fsum(new)/fsum(old)
        print(label, "seconds, wins, saved %, speedup", fsum(old), fsum(new), wins,
              round(100*(1-ratio), 5), round(1/ratio, 5))
        gates[label] = wins >= 3
        if label in ("checking","complete"):
            gates[label] &= ratio <= .95
        if label == "primary":
            gates[label] &= ratio < 1
    print("Acceptance", gates, "all metrics", all(gates.values()), "fault, restore seconds", fault, restore)


def split_schedule():
    # The last plain interval absorbs the exact difference in candidate widths.
    runner = supervisor()
    previous = runner.latest(RACE/"cuda-gfn-product",recovery.TRIAL)
    with redirect_stdout(None):
        report = inspect_run(previous, runner)
        prices = tuple(map(float, recovery.measurements(report["trial"])[2:]))
    assert prices == (6.885231, 11.020750, .917122, .803926)
    upper = recovery.cap(2750, ROWS, DIRECT, False, prices)
    counts = Counter()
    total = 0
    shape = ((106,1047776,3100,True), (143,1047776,2750,False), (69,1047777,2750,False))
    for copies, size, block, mixed in shape:
        assert block % DIRECT != DIRECT-1 and block >= ROWS
        squares, products, _ = joint_cost(size, mixed, block)
        moves = (size-1)//block+2
        seconds = 10+fsum(a*b for a,b in zip(prices,(squares,products,moves,ROWS+1)))/1000
        assert seconds <= upper
        counts.update(squares=copies*squares, products=copies*products, widen=copies*moves,
                      compares=copies*(ROWS+1), steps=copies*size)
        total += copies*seconds
        print("Shape", copies, size, block, "per interval seconds", seconds)
    assert counts["steps"] == TOTAL and 106*1047776 >= MIXED
    assert 332192805-(TOTAL-1047777) > 2750
    envelope = total-seconds+upper
    print("Two spacings", dict(counts), "seconds, envelope, interval cap", total, envelope, upper)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    parser = ArgumentParser()
    parser.add_argument("attempt")
    runner = supervisor(Trial)
    folder = runner.latest(RACE/("cuda-"+Trial.name),parser.parse_args().attempt)
    report = inspect_run(folder,runner)
    inputs(folder/"source")
    timings(report)
    price(lengths(TOTAL,BLOCK))
    split_schedule()
