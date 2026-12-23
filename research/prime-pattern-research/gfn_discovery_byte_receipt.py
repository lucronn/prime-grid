"""Validate the connected S/M/F comparison and independently recount both clocks."""

from contextlib import redirect_stdout
from decimal import Decimal, localcontext
from fractions import Fraction
import re

from gfn_discovery_byte_compare import ORDERS, SUCCESS
import gfn_discovery_signed_middle_receipt as connected
from gfn_family_column_connected_recount import MS, STEPS, Visit, contrast, ns, require
from gfn_family_column_confirm import ENDS
from gfn_family_column_middle_t4 import canonical


REVERSED = tuple(order[::-1] for order in ORDERS)
REGISTERS = {"S": (60, 60), "M": (64, 64), "F": (64, 64)}


def recount(lines, orders, seconds):
    """Parse the raw durations a second time, with integer nanosecond arithmetic."""
    tags = ("SETUP ", "REFERENCE ", "BEGIN ", "SENSOR ", "TIMED ", "BOUNDARY ")
    timings = iter(line for line in lines if line.startswith(tags))

    def times(prefix, count):
        line = next(timings, "")
        fields = line.removeprefix(prefix + " ").split(" ")
        require(line.startswith(prefix + " ") and len(fields) == count, "expected " + prefix)
        return tuple(map(ns, fields))

    setup = {arm: times("SETUP " + arm, 1)[0] for arm in "SMF"}
    spent = sum(setup.values())
    start = 1
    for end in ENDS:
        spent += times(f"REFERENCE {start} {end}", 1)[0]
        start = end + 1
    visits = {arm: [] for arm in setup}
    hot = True
    earliest2 = 0  # Twice the timestamp preserves half an odd host duration.
    for r, order in enumerate(orders):
        block = r // 2
        start = ENDS[block] + 1
        triples = (800, 812, 801, 800)[block]
        redraw = sum(times(f"BEGIN {r} {start} {STEPS} {triples}", 2))
        spent += redraw
        if r:
            earliest2 += 2 * redraw
        for slot in range(4):
            sensor = next(timings, "").split()
            require(len(sensor) == 5 and sensor[:3] == ["SENSOR", str(r), str(slot)], "wrong sensor")
            mhz, temp = map(int, sensor[3:])
            require(0 < mhz <= 3000 and 0 < temp <= 120, "invalid sensor")
            if r >= 2:
                hot &= temp >= 74
            if slot == 3:
                break
            arm = order[slot]
            gpu, host, midpoint = times(f"TIMED {r} {arm}", 3)
            publish, restore = times(f"BOUNDARY {r} {arm}", 2)
            require(50 * abs(host - gpu) <= gpu, "inconsistent clocks")
            require(2 * midpoint - host + 8 >= earliest2, "overlapping visits")
            earliest2 = 2 * (midpoint + publish + restore) + host
            spent += host + publish + restore
            if r >= 2:
                visits[arm].append(Visit(gpu, host, publish, restore, redraw))
    require(next(timings, None) is None, "extra timings")
    duration = Fraction(str(seconds)) * 10**9
    require(max(2 * spent, earliest2) <= 2 * duration <= 2 * 660 * 10**9,
            "incorrect trial duration")

    inclusive = {arm: sum(v.host + v.publish + v.restore + v.redraw for v in rows)
                 for arm, rows in visits.items()}
    results = {}
    for arm in "MF":
        projected = ["KR" if order.index("S") < order.index(arm) else "RK" for order in orders[2:]]
        passed = hot and inclusive[arm] < inclusive["S"]
        worst = Fraction(0)
        for clock in ("gpu", "host"):
            print(f"Independent {clock} comparison, K = S, R = {arm}")
            control = [getattr(v, clock) for v in visits["S"]]
            candidate = [getattr(v, clock) for v in visits[arm]]
            ok, ratio = contrast(projected, control, candidate)
            passed &= ok
            worst = max(worst, ratio)
        peak = Fraction(max(max(v.gpu, v.host) for v in visits[arm]), STEPS * MS)
        setup_ms = Fraction(max(setup["S"], setup[arm]), MS)
        paired = visits["S"] + visits[arm]
        fees = tuple(Fraction(max(getattr(v, key) for v in paired), MS)
                     for key in ("publish", "restore", "redraw"))
        results[arm] = passed, worst, peak, setup_ms, fees
    return results


def assess(report, original, orders):
    """Return the two exact timing verdicts and paired costs after both audits agree."""
    orders = tuple(orders)
    require(orders in (ORDERS, REVERSED) and tuple(report.get("order", orders)) == orders,
            "unexpected byte comparison order")
    require(report["attempt"] != original["attempt"], "reused original attempt")
    require(report.get("trial_exit", 0) == 0 and "error" not in report, "failed comparison")
    for line, step in zip(original["trial"].splitlines()[-6:-1], ENDS, strict=True):
        require(re.fullmatch(rf"CANONICAL {step} [0-9a-f]{{64}} [0-9a-f]{{64}}", line),
                "malformed original image")
    lines = report["trial"].splitlines()
    require(lines[-19:] == [*canonical(original), SUCCESS], "wrong canonical images or success")
    for factor in (1, 3):
        require(lines.count(f"PARITY KERNEL {factor} 64 65536 1") == 1, "wrong parity kernel")
    clean = dict(report, trial="\n".join(lines[:-19] + [SUCCESS]))
    with localcontext() as context:
        context.prec = 60
        rows, fees, sensors, setup = connected.read(
            clean, orders=orders, success=SUCCESS, registers=lambda build: REGISTERS,
            reference_end=6364)
        # Only the decimal scorer calls the control K. The parser sees the actual arm names.

        def labels(values):
            return {(r, arm.replace("S", "K")): value for (r, arm), value in values.items()}

        scores = connected.assess_rows(
            labels(rows), labels(fees), sensors, {a.replace("S", "K"): v for a, v in setup.items()},
            orders=tuple(order.replace("S", "K") for order in orders))
        total = {a: sum(rows[r, a][1] + sum(fees[r, a]) for r in connected.SCORED)
                 for a in setup}
        exact = recount(lines, orders, report["trial_seconds"])

        def decimal(x):
            return Decimal(x.numerator) / x.denominator

        for arm in "MF":
            passed, ratio, peak, setup_ms, charges = exact[arm]
            eligible, *costs = scores[arm]
            require(passed == (eligible and total[arm] < total["S"]), "timing gate disagreement")
            require(costs == [decimal(ratio), decimal(peak), decimal(setup_ms),
                              tuple(map(decimal, charges))], "timing cost disagreement")
            print(arm, "inclusive saving %", 100 * (1 - total[arm] / total["S"]), "pass", passed)
    print("All 18 canonical images and both clock recounts agree")
    return exact


def fixture(original, orders):
    """Build a synthetic comparison in either order, preserving each slot's timestamp."""
    sample = connected.fixture()
    trial = re.sub(r"\b[KE]\b", lambda m: {"K": "S", "E": "F"}[m[0]], sample["trial"])
    trial = re.sub(r"^(KERNEL S [13]) 64 ", r"\1 60 ", trial, flags=re.M)
    trial = trial.replace(connected.SUCCESS, "\n".join([*canonical(original), SUCCESS]))
    lines = trial.splitlines()
    for r, order in enumerate(orders):
        first = lines.index(f"SENSOR {r} 0 855 75") + 1
        slots = range(first, first + 9, 3)
        visits = {lines[i].split()[2]: (lines[i].rsplit(" ", 1)[0], lines[i+1]) for i in slots}
        for i, arm in zip(slots, order, strict=True):
            prefix, boundary = visits[arm]
            lines[i] = prefix + " " + lines[i].rsplit(" ", 1)[1]
            lines[i+1] = boundary
    return dict(sample, attempt="synthetic", order=list(orders), trial="\n".join(lines))


def self_test(original):
    """Check the inclusive, sensor and ratio gates and reject damaged receipts in both orders."""
    expected = {"M": (True, Fraction(99, 100), Fraction(5940, STEPS), 30, (7, 9, 12)),
                "F": (True, Fraction(199, 200), Fraction(5970, STEPS), 30, (7, 9, 12))}
    rejected = 0
    with redirect_stdout(None):
        for orders in (ORDERS, REVERSED):
            sample = fixture(original, orders)
            trial = sample["trial"]
            assert assess(sample, original, orders) == expected
            # All five reference intervals contribute to the 148.850 s minimum.
            assert assess(dict(sample, trial_seconds=148.85), original, orders) == expected
            unequal = trial.replace("SETUP S 30.", "SETUP S 35.").replace("SETUP F 30.", "SETUP F 40.")
            unequal = unequal.replace("BOUNDARY 3 M 7.", "BOUNDARY 3 M 11.")
            unequal = unequal.replace("BOUNDARY 5 S 7.000000 9.", "BOUNDARY 5 S 7.000000 12.")
            paired = assess(dict(sample, trial=unequal), original, orders)
            assert paired["M"][3:] == (35, (11, 12, 12)) and paired["F"][3:] == (40, (7, 12, 12))
            cold = trial.replace("SENSOR 7 3 855 75", "SENSOR 7 3 855 73")
            assert not any(x[0] for x in assess(dict(sample, trial=cold), original, orders).values())
            costly = re.sub(r"BOUNDARY ([2-7]) F 7\.", r"BOUNDARY \1 F 38.", trial)
            scores = assess(dict(sample, trial=costly), original, orders)
            assert scores["M"] == expected["M"] and scores["F"][:2] == (False, Fraction(199, 200))
            slow = trial.replace("TIMED 7 F 5970.000000 5970.000000", "TIMED 7 F 5970.000000 5970.000001")
            assert not assess(dict(sample, trial=slow), original, orders)["F"][0]
            bad = [dict(trial_seconds=148.849999999), dict(trial_seconds=661), dict(trial_stderr="x"),
                   dict(attempt=original["attempt"]), dict(order=orders[::-1])]
            for old, new in (("PARITY KERNEL 3 64", "PARITY KERNEL 3 63"),
                             ("KERNEL S 1 60", "KERNEL S 1 64"), ("KERNEL M 3 64", "KERNEL M 3 60"),
                             ("KERNEL F 1 64 65536 1", "KERNEL F 1 64 65536 0"),
                             ("REFERENCE 4781 6364", "REFERENCE 4780 6364"),
                             ("WITNESS 1220 0", "WITNESS 1220 1"), ("TIMED 4 F", "TIMED 4 S"),
                             ("BEGIN 5", "BEGIN 6"), ("6000.000000", "5200.000000"),
                             ("MATCH 7 6364", "MATCH 7 6363"), ("RESTART 5", "RESTART 4"),
                             ("VERIFIED 7", "PAIRED 7"), (SUCCESS, SUCCESS + "\nx")):
                assert old in trial
                bad.append(dict(trial=trial.replace(old, new, 1)))
            for i in range(-19, -1):
                lines = trial.splitlines()
                lines[i] = lines[i][:-1] + ("0" if lines[i][-1] != "0" else "1")
                bad.append(dict(trial="\n".join(lines)))
            for change in bad:
                try:
                    assess(dict(sample, **change), original, orders)
                except ValueError:
                    rejected += 1
                    continue
                raise AssertionError("accepted damaged byte comparison")
    print("Synthetic S/M/F receipts passed in both orders, damaged receipts rejected", rejected)
