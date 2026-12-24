"""Independent integer replay of 24 mirrored T4 sweeps against the cold archives."""

from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
import re


ARCHIVES = (
    ("gfn_family_four_deferred.txt", "fe42e9d3fa0d1e741b0cc8c2bec9791d1308788e9a2925a087f385f0d234630b"),
    ("gfn_family_four_deferred_repeat.txt", "8ee88c047d8fe5fb1e2552c822bd5ce38168028bdaaa8d24faab168e5dc2469e"),
)


def archive(index):
    if index not in (0, 1):
        raise ValueError("Expected index 0 or 1")
    name, digest = ARCHIVES[index]
    raw = Path(__file__).with_name(name).read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError("Cold reference changed")
    return raw.decode("ascii").splitlines()


def duration(line, reference):
    prefix, _, seconds = line.rpartition(" ")
    if prefix != reference.rpartition(" ")[0] or not re.fullmatch(r"[0-9]+\.[0-9]{9}", seconds):
        raise ValueError("Wrong timing record or non-time field")
    ns = int(seconds.replace(".", ""))
    if ns <= 0:
        raise ValueError("Nonpositive duration")
    return ns


def score(sweeps, overhead_ns):
    totals = [0, 0, 0]
    halves = [[0, 0], [0, 0]]
    orders = {"immediate-first": [0, 0], "deferred-first": [0, 0]}
    margins = defaultdict(int)
    wins = visits = 0
    for pairs, _ in sweeps:
        for window, start, order, times in pairs:
            visits += 1
            for arm, ns in enumerate(times):
                totals[arm] += ns
            for group in (halves[window // 8], orders[order]):
                group[0] += times[1]
                group[1] += times[2]
            margins[start] += times[1] - times[2]
            wins += times[1] > times[2]
    mhz, celsius = zip(*(reading for _, sensors in sweeps for reading in sensors))
    _, immediate, deferred = totals
    saved = immediate - deferred
    return dict(totals_ns=tuple(totals), wins=wins, visits=visits, distinct_windows=len(margins),
                windows_won=sum(delta > 0 for delta in margins.values()), by_order_ns=orders,
                by_half_ns=halves, min_c=min(celsius), max_c=max(celsius), min_mhz=min(mhz),
                max_mhz=max(mhz), saving=saved/immediate,
                saving_with_overhead=saved/(immediate + visits * overhead_ns))


def check(text, index=0, overhead_ns=0):
    """Charge common extra work once per arm per visit to a window."""
    if not isinstance(overhead_ns, int) or overhead_ns < 0:
        raise ValueError("Expected nonnegative integer overhead")
    ref = archive(index)
    rows = text.splitlines()
    if len(rows) != 52 + 24*129 + 2 or rows[:6] != ref[:6] or rows[-1] != ref[-1]:
        raise ValueError("Unexpected length, device, resources or terminator")
    setup = duration(rows[6], ref[6])
    elapsed = setup + sum(duration(rows[i], ref[i]) for i in range(7, 52))
    sweeps = []
    for sweep in range(24):
        marker = 52 + 129*sweep
        if rows[marker] != f"SWEEP {sweep}":
            raise ValueError("Missing sweep or wrong sweep order")
        pairs, sensors = [], []
        for window in range(16):
            offset = 52 + 8*window
            block = rows[marker+1+8*window:marker+9+8*window]
            for slot in (0, 7):
                prefix = ref[offset+slot].rsplit(" ", 2)[0]
                reading = re.fullmatch(prefix + r" ([0-9]{1,4}) ([0-9]{1,3})", block[slot])
                if not reading or not 1 <= int(reading[1]) <= 3000 or not 1 <= int(reading[2]) <= 120:
                    raise ValueError("Invalid sensor location or reading")
                sensors.append((int(reading[1]), int(reading[2])))
            start = int(ref[offset+1].split()[2])
            for first in (1, 4):
                times = {}
                for j in range(first, first+3):
                    ns = duration(block[j], ref[offset+j])
                    elapsed += ns
                    arm = int(block[j].split()[4])
                    times[arm] = ns
                left, right = [arm for arm in times if arm != 0]
                order = "immediate-first" if left < right else "deferred-first"
                pairs.append((window, start, order, (times[0], times[1], times[2])))
        sweeps.append((pairs, sensors))
    wall = duration(rows[-2], ref[-2])
    if elapsed > wall:
        raise ValueError("Inconsistent total wall time")
    scored = score(sweeps[20:], overhead_ns)
    _, immediate, deferred = scored["totals_ns"]
    # Strictly below 1% iff 100*(immediate-deferred) < immediate + visits*x.
    first = (99*immediate - 100*deferred) // scored["visits"] + 1
    return dict(early=score(sweeps[:1], overhead_ns), scored=scored,
                per_sweep=[score([s], overhead_ns) for s in sweeps[20:]],
                wall_ns=wall, setup_ns=setup, elapsed_ns=elapsed,
                first_below_one_percent_ns=max(0, first))


def self_test():
    if not __debug__:
        raise RuntimeError("Enable all timing checks")
    for index, expected in enumerate(((2225952405, 2002522947), (2155130976, 1934816754))):
        ref = archive(index)
        rows = ref[:52]
        for n in range(24):
            rows.extend([f"SWEEP {n}", *ref[52:-2]])
        rows.extend(["WALL 200.000000000", ref[-1]])
        text = "\n".join(rows)
        result = check(text, index)
        scored = result["scored"]
        assert scored["totals_ns"][1:] == tuple(4*t for t in expected)
        assert scored["wins"] == scored["visits"] == 128
        assert scored["windows_won"] == scored["distinct_windows"] == 16
        assert scored["min_c"] < 74
        boundary = result["first_below_one_percent_ns"]
        assert check(text, index, boundary)["scored"]["saving_with_overhead"] < .01
        assert check(text, index, boundary-1)["scored"]["saving_with_overhead"] >= .01
        for i, replacement in ((1, ""), (7, rows[8]), (50, rows[51]), (52, "SWEEP 1"),
                               (53, "SENSOR 0 0 0 74"), (54, rows[55]), (-4, rows[-5]),
                               (-3, "SENSOR 15 1 800 121"), (-2, "WALL 10.000000000"),
                               (-1, "PASS")):
            damaged = rows.copy()
            damaged[i] = replacement
            try:
                check("\n".join(damaged), index)
            except ValueError:
                continue
            raise AssertionError(f"Accepted damage at row {i}")
    print("Checked two expanded archives, both overhead boundaries and 20 damaged receipts")


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("receipt", type=Path, nargs="?")
    cli.add_argument("--replication", action="store_true")
    cli.add_argument("--overhead-ns", type=int, default=0)
    args = cli.parse_args()
    if args.receipt is None:
        self_test()
    else:
        print(json.dumps(check(args.receipt.read_text("ascii"), int(args.replication), args.overhead_ns)))
