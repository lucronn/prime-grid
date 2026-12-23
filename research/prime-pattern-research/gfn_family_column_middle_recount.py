"""Recount staged K/N/B trials independently of the decimal receipt parser.

The caller checks the build, trial identity, lease and each digest against
the archived arithmetic reference. Here all timings use integer nanoseconds.
"""

from contextlib import redirect_stdout
from fractions import Fraction
import re

from gfn_family_column_connected_recount import MS, STEPS, Visit, contrast, ns, require


ORDERS = ("KBN", "NBK", "KNB", "BNK", "NBK", "KBN", "BKN", "NKB")
REVERSED = tuple(order[::-1] for order in ORDERS)
ENDS = (28, 1612, 3196, 4780, 6364)
SHAPE = "23068672 2097152"


def measurements(trial, orders, trial_seconds):
    """Check every timing record, discarding the first two rounds only after validation."""
    require(orders in (ORDERS, REVERSED), "unexpected staged middle order")
    lines = iter(trial.splitlines())

    def expect(text):
        require(next(lines, None) == text, f"expected {text}")

    def times(prefix, count):
        line = next(lines, "")
        fields = line.removeprefix(prefix + " ").split(" ")
        require(line.startswith(prefix + " ") and len(fields) == count, f"expected {prefix}")
        return tuple(map(ns, fields))

    expect("DEVICE Tesla T4 7.5 40 1")
    for factor in (1, 3):
        require(re.fullmatch(rf"PARITY KERNEL {factor} [1-9][0-9]? 65536 1", next(lines, "")),
                "missing warm kernel")
    for i, draw in enumerate((1212, 1220)):
        expect(f"WITNESS {draw} {1-i}")
        expect(f"WARM {i} 15E064A8 3")
    expect(f"CHAIN START 15E064A8 28 {SHAPE} 7")
    setup = {}
    for arm in "KNB":
        setup[arm], = times(f"SETUP {arm}", 1)
        for factor in (1, 3):
            expect(f"KERNEL {arm} {factor} 60 65536 1")

    spent = sum(setup.values())
    for start, end in ((1, 28), (29, 1612), (1613, 3196)):
        duration, = times(f"REFERENCE {start} {end}", 1)
        spent += duration
    visits = {arm: [] for arm in setup}
    clocks, temps = [], []
    earliest2 = 0  # Double the timestamps to preserve the half-nanosecond of odd host times.
    for r, order in enumerate(orders):
        block = r // 2
        start, end = ENDS[block] + 1, ENDS[block + 1]
        triples = (800, 812, 801, 800)[block]
        redraw = sum(times(f"BEGIN {r} {start} {STEPS} {triples}", 2))
        spent += redraw
        if r:
            earliest2 += 2 * redraw
        for slot in range(4):
            sensor = re.fullmatch(rf"SENSOR {r} {slot} ([0-9]{{1,4}}) ([0-9]{{1,3}})", next(lines, ""))
            require(sensor, "missing sensor")
            mhz, temp = map(int, sensor.groups())
            require(0 < mhz <= 3000 and 0 < temp <= 120, "invalid sensor")
            if r >= 2:
                clocks.append(mhz)
                temps.append(temp)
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
        expect(f"MATCH {r} {end} {SHAPE}")
        if r in (1, 3, 5):
            expect(f"RESTART {r} {end}")

    expect("VERIFIED WARM 28 2")
    for r in range(8):
        label = "VERIFIED" if r < 4 else "PAIRED"
        expect(f"{label} {r} {ENDS[r//2+1]} LIVE+COLD {SHAPE}")
    for step in ENDS:
        canonical = next(lines, "")
        require(re.fullmatch(rf"CANONICAL {step} [a-f0-9]{{64}} [a-f0-9]{{64}}", canonical),
                "invalid canonical image")
        for _ in range(1 if step == 28 else 3):
            expect(canonical)
    expect("PASS STAGED MIDDLE")
    require(next(lines, None) is None, "trailing trial data")
    duration = Fraction(str(trial_seconds)) * 10**9
    require(max(2 * spent, earliest2) <= 2 * duration <= 2 * 660 * 10**9, "incorrect trial duration")
    print("Scored sensors", len(temps), "MHz", min(clocks), max(clocks), "°C", min(temps), max(temps))
    return setup, visits, min(temps) >= 74


def recount(trial: str, orders: tuple[str, ...], *, trial_seconds=660):
    """Return exact five-tuples for N and B, with fees and timing gates paired to K."""
    setup, visits, hot = measurements(trial, orders, trial_seconds)
    inclusive = {arm: sum(v.host + v.publish + v.restore + v.redraw for v in rows)
                 for arm, rows in visits.items()}
    scores = {}
    for arm in "NB":
        # Project each order onto this pair for the two-arm integer scorer.
        projected = ["KR" if order.index("K") < order.index(arm) else "RK" for order in orders[2:]]
        worst = Fraction(0)
        passed = hot and inclusive[arm] < inclusive["K"]
        for clock in ("gpu", "host"):
            print(f"Independent {clock} contrast, R = {arm}")
            control = [getattr(v, clock) for v in visits["K"]]
            candidate = [getattr(v, clock) for v in visits[arm]]
            ok, ratio = contrast(projected, control, candidate)
            passed &= ok
            worst = max(worst, ratio)
        print(f"Inclusive host K/{arm} ms {inclusive['K']/MS:.6f} {inclusive[arm]/MS:.6f}",
              "timing pass", passed)
        peak = Fraction(max(max(v.gpu, v.host) for v in visits[arm]), STEPS * MS)
        setup_ms = Fraction(max(setup["K"], setup[arm]), MS)
        paired = visits["K"] + visits[arm]
        fees = tuple(Fraction(max(getattr(v, key) for v in paired), MS)
                     for key in ("publish", "restore", "redraw"))
        scores[arm] = passed, worst, peak, setup_ms, fees
    return scores


def self_test():
    """Exercise the gate boundary, both slot orders, warmups and fee isolation."""
    from gfn_discovery_middle_reuse_receipt import fixture

    trial = fixture()["trial"]
    trial = re.sub(r"^REFERENCE (3197|4781) .*\n", "", trial, flags=re.M)
    trial = re.sub(r"^VERIFIED ([4-7]) ", r"PAIRED \1 ", trial, flags=re.M)
    trial = re.sub(r"^(KERNEL [KNB] [13]) 64 ", r"\1 60 ", trial, flags=re.M)
    images = [f"CANONICAL {step} {step:064x} {step+1:064x}" for step in ENDS
              for _ in range(2 if step == 28 else 4)]
    trial = trial.replace("PASS MIDDLE REUSE", "\n".join([*images, "PASS STAGED MIDDLE"]))
    trial = trial.replace("SETUP K 30.", "SETUP K 35.").replace("SETUP B 30.", "SETUP B 40.")
    trial = trial.replace("BOUNDARY 0 K 7.", "BOUNDARY 0 K 17.")
    trial = trial.replace("BOUNDARY 3 N 7.", "BOUNDARY 3 N 11.")
    trial = trial.replace("BOUNDARY 5 K 7.000000 9.", "BOUNDARY 5 K 7.000000 12.")
    trial = trial.replace("SENSOR 0 3 855 75", "SENSOR 0 3 855 67")
    expected = {"N": (True, Fraction(99, 100), Fraction(5940, STEPS), 35, (11, 12, 12)),
                "B": (True, Fraction(199, 200), Fraction(5970, STEPS), 40, (7, 12, 12))}
    broken = (("KERNEL N 3 60", "KERNEL N 3 64"), ("1584 812", "1584 810"),
              ("SENSOR 2 3", "SENSOR 2 2"), ("TIMED 4 B", "TIMED 4 K"),
              ("3000.000000", "2999.999995"), ("6000.000000", "5200.000000"),
              ("BOUNDARY 0 K 17.", "BOUNDARY 0 K 93."), ("MATCH 7 6364", "MATCH 7 6363"),
              ("RESTART 5", "RESTART 4"), ("PAIRED 4", "VERIFIED 4"),
              (images[-1], images[-1][:-1] + "a"), ("PASS STAGED MIDDLE", "PASS STAGED MIDDLE\nx"))
    with redirect_stdout(None):
        assert recount(trial, ORDERS, trial_seconds=180) == expected
        # Swap the end visits but retain the timestamps assigned to their slots.
        original = trial.splitlines()
        reverse = original.copy()
        for r in range(8):
            start = reverse.index(f"SENSOR {r} 0 855 75")
            first, last = start + 1, start + 7
            for dest, src in ((first, last), (last, first)):
                midpoint = original[dest].rsplit(" ", 1)[1]
                reverse[dest] = original[src].rsplit(" ", 1)[0] + " " + midpoint
                reverse[dest + 1] = original[src + 1]
        assert recount("\n".join(reverse), REVERSED) == expected
        biased = trial
        for r in range(2, 8):
            duration = 5970 if r in (3, 4, 7) else 5910
            biased = biased.replace(f"TIMED {r} N 5940.000000 5940.",
                                    f"TIMED {r} N {duration}.000000 {duration}.")
        # N is slower when going first. Its order group differs from B's on rounds 6 and 7.
        assert recount(biased, ORDERS)["N"][:2] == (True, Fraction(199, 200))
        tied = trial.replace("TIMED 2 N 5940.000000 5940.", "TIMED 2 N 6060.000000 6060.")
        assert recount(tied, ORDERS)["N"][:2] == (False, 1)
        cold = trial.replace("SENSOR 7 3 855 75", "SENSOR 7 3 855 73")
        assert not any(row[0] for row in recount(cold, ORDERS).values())
        slow = trial.replace("TIMED 7 B 5970.000000 5970.000000", "TIMED 7 B 5970.000000 5970.000001")
        assert not recount(slow, ORDERS)["B"][0]
        costly = re.sub(r"BOUNDARY ([2-7]) B 7\.", r"BOUNDARY \1 B 38.", trial)
        scores = recount(costly, ORDERS)
        assert not scores["B"][0] and scores["B"][1] == Fraction(199, 200)
        assert scores["N"] == expected["N"]
        for old, new in broken:
            assert old in trial and old != new
            try:
                recount(trial.replace(old, new, 1), ORDERS)
            except ValueError:
                continue
            raise AssertionError(f"accepted damaged record {new}")
    print("Integer middle recount passed both orders, fee and clock controls, rejected", len(broken), "mutations")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable integer recount tests")
    self_test()
