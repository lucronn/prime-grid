"""Independent timing audit for one d=484 receipt or a reversed-order pair.

Read the printed millisecond fields as integer nanoseconds. Use only exact
rational comparisons for timing gates and prices. The trial verifier checks
the sources, native instructions, arithmetic, checkpoints and lease.
"""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import re
from typing import NamedTuple


MS = 1_000_000
STEPS = 1584
ORDERS = ("KR", "RK", "KR", "RK", "RK", "KR", "KR", "RK")
REVERSED = tuple(order[::-1] for order in ORDERS)


class Visit(NamedTuple):
    gpu: int
    host: int
    publish: int
    restore: int
    redraw: int


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def ns(field):
    require(re.fullmatch(r"[0-9]{1,6}\.[0-9]{6}", field), "invalid millisecond field")
    value = int(field.replace(".", ""))
    require(value > 0, "nonpositive duration")
    return value


def measurements(report):
    require(report["trial_exit"] == 0 and not report["trial_stderr"] and "error" not in report,
            "failed trial")
    require((report["multiplier"], report["steps"], report["scored_steps"]) == (484, 6364, 19008),
            "wrong workload")
    orders = tuple(report["order"])
    require(orders in (ORDERS, REVERSED), "unexpected order")
    lines = report["trial"].splitlines()
    require(lines and lines[0] == "DEVICE Tesla T4 7.5 40 1" and lines[-1].startswith("PASS "),
            "wrong device or missing completion")
    setups = [line.split() for line in lines if line.startswith("SETUP ")]
    require([row[:2] for row in setups] == [["SETUP", "K"], ["SETUP", "R"]],
            "missing or duplicate setup")
    setup_times = [ns(value) for _, _, value in setups]

    # The reference or preheat before BEGIN and the post-run validation differ
    # between the two experiments. The actual comparison is contiguous.
    begin = next((i for i, line in enumerate(lines) if line.startswith("BEGIN ")), len(lines))
    body = iter(lines[begin:])
    visits = {"K": [], "R": []}
    clocks, temps = [], []
    spent = sum(setup_times)
    for line in lines[:begin]:
        if line.startswith("REFERENCE "):
            spent += ns(line.split()[-1])
    earliest2 = 0  # Twice nanoseconds, so odd host durations retain both halves.
    for r, order in enumerate(orders):
        block = r // 2
        start = 29 + STEPS*block
        end = start + STEPS - 1
        triples = (800, 812, 801, 800)[block]
        fields = next(body, "").split()
        require(len(fields) == 7 and fields[:5] == f"BEGIN {r} {start} {STEPS} {triples}".split(),
                f"wrong interval at round {r}")
        redraw = ns(fields[5]) + ns(fields[6])
        spent += redraw
        if r:
            earliest2 += 2*redraw
        for slot in range(3):
            sensor = re.fullmatch(rf"SENSOR {r} {slot} ([0-9]{{1,4}}) ([0-9]{{1,3}})", next(body, ""))
            require(sensor, "missing sensor record")
            mhz, temp = map(int, sensor.groups())
            require(0 < mhz <= 3000 and 0 < temp <= 120, "invalid sensor")
            if r >= 2:
                clocks.append(mhz)
                temps.append(temp)
            if slot == 2:
                break
            arm = order[slot]
            timed = next(body, "").split()
            fees = next(body, "").split()
            require(len(timed) == 6 and timed[:3] == ["TIMED", str(r), arm], "wrong visit order")
            require(len(fees) == 5 and fees[:3] == ["BOUNDARY", str(r), arm], "wrong boundary")
            gpu, host, midpoint = map(ns, timed[3:])
            publish, restore = map(ns, fees[3:])
            require(50*abs(host-gpu) <= gpu, "inconsistent clocks")
            require(2*midpoint-host+8 >= earliest2, "overlapping visits")
            earliest2 = 2*(midpoint+publish+restore) + host
            spent += host + publish + restore
            if r >= 2:
                visits[arm].append(Visit(gpu, host, publish, restore, redraw))
        require(next(body, "") == f"MATCH {r} {end} 23068672 2097152", "endpoint mismatch")
        if r in (1, 3, 5):
            require(next(body, "") == f"RESTART {r} {end}", "restart mismatch")

    timing_tags = ("BEGIN ", "TIMED ", "BOUNDARY ", "MATCH ", "RESTART ")
    for line in lines[:begin] + list(body):
        require(not line.startswith(timing_tags), "extra comparison records")
        # Optional preheating emits sensor records in a different round range.
        if line.startswith("SENSOR "):
            require(int(line.split()[1]) >= len(orders), "extra comparison sensor")
    elapsed = Fraction(str(report["trial_seconds"])) * 1_000_000_000
    require(max(2*spent, earliest2) <= 2*elapsed, "times exceed reported duration")
    return orders[2:], max(setup_times), visits, clocks, temps


def contrast(orders, control, staged):
    """Form the six paired differences, summing times before taking ratios."""
    k, s = sum(control), sum(staged)
    wins = sum(x > y for x, y in zip(control, staged, strict=True))
    drift = [Fraction(abs(sum(row[3:])-sum(row[:3])), sum(row[:3])) for row in (control, staged)]
    ratios = {"all": Fraction(s, k)}
    for i, (x, y) in enumerate(zip(control, staged, strict=True)):
        ratios[f"omit {i+2}"] = Fraction(s-y, k-x)
    for i in (0, 2, 4):
        ratios[f"rounds {i+2}/{i+3}"] = Fraction(sum(staged[i:i+2]), sum(control[i:i+2]))
    ratios["early"] = Fraction(sum(staged[:3]), sum(control[:3]))
    ratios["late"] = Fraction(sum(staged[3:]), sum(control[3:]))
    for first in ("KR", "RK"):
        indexes = [i for i, order in enumerate(orders) if order == first]
        ratios[first] = Fraction(sum(staged[i] for i in indexes), sum(control[i] for i in indexes))
    passed = wins >= 5 and 200*s <= 199*k and max(drift) <= Fraction(1, 50) and max(ratios.values()) < 1
    worst = max(ratios, key=ratios.get)
    print(f"  K/R ms {k/MS:.6f} {s/MS:.6f}  saved {100*(k-s)/k:.6f}%  wins {wins}/6"
          f"  drift % {float(100*drift[0]):.6f} {float(100*drift[1]):.6f}  pass {passed}")
    print("  savings %", ", ".join(f"{name} {float(100*(1-ratio)):.6f}" for name, ratio in ratios.items()))
    print("  worst", worst, ratios[worst])
    return passed, ratios[worst]


def recount(report):
    orders, setup, visits, clocks, temps = measurements(report)
    print(report["attempt"], "scored", *orders, "MHz", min(clocks), max(clocks),
          "°C", min(temps), max(temps))
    passed = min(temps) >= 74
    worst = Fraction(0)
    for clock in ("gpu", "host"):
        print(clock)
        rows = [[getattr(v, clock) for v in visits[arm]] for arm in "KR"]
        ok, ratio = contrast(orders, *rows)
        passed &= ok
        worst = max(worst, ratio)
    k, s = (sum(v.host + v.publish + v.restore + v.redraw for v in visits[arm]) for arm in "KR")
    print(f"Host with boundaries K/R ms {k/MS:.6f} {s/MS:.6f}  saved {100*(k-s)/k:.6f}%")
    peak = Fraction(max(max(v.gpu, v.host) for v in visits["R"]), STEPS*MS)
    fees = tuple(Fraction(max(getattr(v, key) for v in visits["K"] + visits["R"]), MS)
                 for key in ("publish", "restore", "redraw"))
    return passed, worst, peak, Fraction(setup, MS), fees


def display(result):
    passed, ratio, peak, setup, fees = result
    print("Timing gate", passed, "worst R/K", ratio, f"{float(ratio):.12f}",
          "absolute peak ms/step", peak, f"{float(peak):.12f}")
    print("Setup, publication, restoration, redraw ms", *(f"{float(v):.6f}" for v in (setup, *fees)))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("reports", type=Path, nargs="+")
    paths = parser.parse_args().reports
    require(len(paths) <= 2, "expected one run or a reversed pair")
    results, attempts, orders = [], set(), set()
    for path in paths:
        data = path.read_bytes()
        print(path, "SHA-256", sha256(data).hexdigest())
        report = json.loads(data)
        attempts.add(report["attempt"])
        orders.add(tuple(report["order"]))
        result = recount(report)
        display(result)
        results.append(result)
    if len(results) == 2:
        require(len(attempts) == len(orders) == 2, "expected distinct attempts with opposite orders")
        passes, ratios, peaks, setups, fees = zip(*results, strict=True)
        print("Componentwise worst across both runs")
        charges = tuple(map(max, zip(*fees, strict=True)))
        display((all(passes), max(ratios), max(peaks), max(setups), charges))


if __name__ == "__main__":
    main()
