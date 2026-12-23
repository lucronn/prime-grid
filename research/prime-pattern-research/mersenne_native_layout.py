"""Matched T4 measurements of arithmetic, readback, two checks and storage layout."""

from math import isfinite
import re
from statistics import mean

from mersenne_native_checked import INTERVAL, PLANS, results, validate_controls


# (transform in Miwords, two-field checks, in-place storage)
PLANS_BY_NAME = {
    "standard": (11, False, 1),
    "plain": (10, False, 1),
    "in-place": (10, True, 1),
    "separate": (10, True, 0),
}
ORDER = tuple(PLANS_BY_NAME)
LONG = 2048


def visits():
    sequence = [("standard", "recover"), ("in-place", "alias"), ("separate", "alias")]
    for index, name in enumerate(ORDER + ORDER[::-1]):
        sequence.append((name, "compare" if index else "record"))
    requests = []
    for name, mode in sequence:
        size, guard, inplace = PLANS_BY_NAME[name]
        requests.append(dict(name=name, size=size, guard=guard, inplace=inplace, mode=mode))
    return requests


def controls(log, size):
    validate_controls(log, size, even=True)
    if size == 10:
        alarms = re.findall(r"^CHECKSUM .* near=(\d+) wide=(\d+) discrepancy=", log, re.M)
        expected = [536870383]*3 + [2516069073, 3557457959, 2295840348, 1605618879, 737170867, 2819948639]
        if [int(wide) for _, wide in alarms] != expected:
            raise ValueError("unexpected wide checksum")
        if [int(near) > 0 for near, _ in alarms] != [False]*3 + [True]*2 + [False]*4:
            raise ValueError("unexpected near-limit signal")


def timings(log, size, compare, guard):
    short, marker, long = log.partition("BEGIN_LONG 64 2048\n")
    if not marker:
        raise ValueError("missing longer run")
    results(short, size, compare, guard=guard)
    checks = [row for row in long.splitlines() if row.startswith("CHECKED ")]
    if checks != (["CHECKED 2144 discrepancy=0"] if guard else []):
        raise ValueError("incorrect long checksum count")
    matches = ["seed residue", "seed product", "cumulative base-3 identity"]
    if compare:
        matches.extend(["residue", "product"])
    if [row[5:] for row in long.splitlines() if row.startswith("PASS ")] != matches:
        raise ValueError("incomplete long comparison")
    rows = [row.split() for row in long.splitlines() if row.startswith("INTERVAL ")]
    if len(rows) != 1 or rows[0][1] != "2053":
        raise ValueError("unexpected long endpoint")
    times = [float(x) for x in rows[0][2:]]
    if len(times) != 7 or not all(isfinite(t) and t > 0 for t in times) or abs(sum(times[:4])-times[4]) > 1:
        raise ValueError("inconsistent long timing")
    short_rows = [row.split() for row in short.splitlines() if row.startswith("INTERVAL ")]
    short_core = mean(sum(map(float, row[2:5]))/INTERVAL for row in short_rows)
    return [short_core, *[t/LONG for t in times[:4]], sum(times[:3])/LONG, times[4]/LONG]


def verify_layout(report):
    sequence = visits()
    hashes = report["long_hashes"]
    if set(hashes) != {"residue", "product"} or not all(re.fullmatch("[0-9a-f]{64}", h) for h in hashes.values()):
        raise ValueError("missing long register hashes")
    samples = {name: [] for name in ORDER}
    for request, trial in zip(sequence, report["trials"], strict=True):
        if any(trial[k] != v for k, v in request.items()):
            raise ValueError("unexpected visit order")
        size, name, mode = trial["size"], trial["name"], trial["mode"]
        log = trial["log"]
        options = re.findall(r"^CUDA_OPTIONS graphs=(\d) inplace=(\d) long_carry=0 cache=1$", log, re.M)
        if options != [(str(int(size == 11)), str(trial["inplace"]))]:
            raise ValueError("wrong graph or layout setting")
        if f"FFT: {size}M {PLANS[f'{size}x1024']} " not in log:
            raise ValueError("wrong transform plan")
        if mode in ("alias", "recover"):
            controls(log, size)
        else:
            row = timings(log, size, mode == "compare", trial["guard"])
            samples[name].append(row)

    print("PASS four independent short GMP registers and both long registers across eight visits")
    print("ms/advance: short core, long squares, products, verification, readback, long core, active")
    averages = {}
    for name, pairs in samples.items():
        averages[name] = [mean(col) for col in zip(*pairs)]
        print(name, *(f"{n:.6f}" for n in averages[name]))
        print("long core by visit", *(f"{row[-2]:.6f}" for row in pairs))
    for candidate, base in (("plain", "standard"), ("in-place", "plain"),
                            ("in-place", "separate"), ("in-place", "standard")):
        ratios = [1-x/y for x, y in zip(averages[candidate], averages[base])]
        print(f"{candidate} vs {base}, saving {ratios[-2]:.3%} long core, {ratios[-1]:.3%} active")
    return samples
