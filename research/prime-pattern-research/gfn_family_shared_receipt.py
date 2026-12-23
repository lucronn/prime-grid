"""Validate the paired physical shared-verifier transcripts and reprice them."""

from decimal import Decimal
from math import ceil
from statistics import median
import re

from gfn_family_shared_t4 import Trial
from gfn_t4 import require


MANIFESTS = {"bcfe172b9d1e453ea046d4d4109a5d5f27fd4c8dbfe55b2a8f669e01f22cbddb"}
ORDERS = ("STP", "PTS", "TSP", "PST", "TPS", "SPT")
# Resource record label, unique symbol fragment, threads, static shared bytes.
KERNELS = (
    ("forward", "7columnsILb0ELb0EE", 512, 32768),
    ("square", "6middleILb0EE", 256, 16384),
    ("product", "14product_middleE", 256, 16384),
    ("inverse", "7columnsILb0ELb1EE", 512, 32768),
    ("carry", "11shared_wide5carryE", 256, 26832),
)
TIME = r"([0-9]+\.[0-9]{6})"


def duration(ms):
    value = Decimal(ms)
    require(value.is_finite() and 0 < value < 360000, "invalid duration")
    return int(value*1_000_000)


def resource(lines, listing, spec):
    name, token, threads, shared = spec
    row = next(lines)
    match = re.fullmatch(rf"RESOURCE {name} {threads} (\d+) {shared} (\d+) (\d+)", row)
    require(match is not None, "bad resource line "+row)
    registers, local, occupancy = map(int, match.groups())
    require(0 < registers <= 255 and 1 <= occupancy <= 1024//threads, "bad residency")
    pattern = (r"Function properties for (\w*"+token+r"\w*)\n"
               r"\s*(\d+) bytes stack frame, (\d+) bytes spill stores, (\d+) bytes spill loads\n"
               r"[^\n]*Used (\d+) registers\b([^\n]*)")
    entry, = re.findall(pattern, listing)
    stack, stores, loads, counted = map(int, entry[1:5])
    require(counted == registers and re.findall(r"(\d+) bytes smem\b", entry[-1]) == [str(shared)],
            "assembler and runtime disagree")
    return registers, occupancy, local, stack, stores, loads


def parse(report):
    for key, value in Trial.identity.items():
        require(report.get(key) == value and type(report[key]) is type(value), "device identity")
    require(not report["trial_stderr"].strip(), "execution diagnostic")
    builds = report["build"].split("COMPILED ")
    require(len(builds) == 3 and not builds[0], "missing or extra builds")
    lines = iter(report["trial"].splitlines())

    def take(text):
        actual = next(lines)
        require(actual == text, "unexpected output "+actual)

    samples, gpu_rates, scans, resources, sensors = {}, {}, {}, {}, {}
    timed = 0
    for j, (d, triples, tail) in enumerate(((484, 24, 1), (538, 34, 27))):
        listing = builds[j+1]
        require(listing.startswith(str(d)+"\n"), "wrong compiler order")
        take(f"DEVICE {d} Tesla T4 7.5 40")
        resources[d] = {spec[0]:resource(lines, listing, spec) for spec in KERNELS}
        take("ARENA 18 100663296 12582912 OVERLAP REJECTED")
        take(f"PREFIX 60 {triples} 4 25165824")
        take(f"RESTART 113 9 {tail}")
        group = re.fullmatch(rf"GROUP 3534 78 11 {TIME} {TIME} STALE REJECTED", next(lines))
        require(group is not None, "unverified weighted schedule")
        arithmetic, complete = map(duration, group.groups())
        require(arithmetic < complete, "incorrect endpoint timing")
        timed += complete
        scans[d] = arithmetic, complete
        take(f"PREFIX 60 {triples} 4 25165824")
        take("VERIFIED STPP 3x32 DAMAGE REJECTED")
        samples[d] = {c: [] for c in "STP"}
        gpu_rates[d] = {c: [] for c in "STP"}
        sensors[d] = []
        for r, order in enumerate(("STP", *ORDERS), -1):
            for slot, arm in enumerate(order):
                sensor = re.fullmatch(rf"SENSOR {r} {slot} (\d+) (\d+)", next(lines))
                require(sensor is not None, "missing sensor")
                mhz, temp = map(int, sensor.groups())
                require(0 < mhz < 3000 and 0 < temp < 120, "sensor out of range")
                sensors[d].append((mhz, temp))
                block = re.fullmatch(rf"BLOCK {r} {slot} {arm} 32 {TIME} {TIME}", next(lines))
                require(block is not None, "wrong arm, round or width")
                gpu, host = map(duration, block.groups())
                require(gpu <= host*1.02 + 200000, "CUDA clock outside host interval")
                timed += host
                if r >= 0:
                    samples[d][arm].append((max(gpu, host)+31)//32)
                    gpu_rates[d][arm].append((gpu+31)//32)
        take("PROTECTED 2 ROOTS 21 ENDPOINTS")
        take(f"PASS PUBLIC {d}")
    take("PASS SHARED DEVICE")
    require(next(lines, None) is None, "extra trial data")
    require(timed < report["trial_seconds"]*1e9, "more timings than execution")
    return samples, gpu_rates, scans, resources, sensors


def assess(report):
    import gfn_family_shared_device_price as calc

    samples, gpu_rates, scans, resources, sensors = parse(report)
    for d in samples:
        print("Plan, resources (regs, occupancy, local, stack, spill stores, loads)", d, resources[d])
        print("Arithmetic, complete ms", *(v/1e6 for v in scans[d]))
        print("Sensor ranges", [(min(x), max(x)) for x in zip(*sensors[d])])
        for arm in "STP":
            costs = samples[d][arm]
            print(d, arm, "ns/step", *costs, "median", median(costs),
                  "device median", median(gpu_rates[d][arm]))
    for mode, bill in calc.summarize(samples).items():
        print("Conditional price using", mode)
        calc.report(bill)
        calc.report_scan(bill, max(value[1] for value in scans.values()))
    return samples, scans


def self_test():
    builds, lines = [], []
    for d, triples, tail in ((484,24,1), (538,34,27)):
        builds.append(f"COMPILED {d}")
        lines.append(f"DEVICE {d} Tesla T4 7.5 40")
        for name, token, threads, shared in KERNELS:
            lines.append(f"RESOURCE {name} {threads} 64 {shared} 0 2")
            builds.extend([f"Function properties for _ZN{token}",
                           "  0 bytes stack frame, 0 bytes spill stores, 0 bytes spill loads",
                           f"  Used 64 registers, {shared} bytes smem"])
        prefix = f"PREFIX 60 {triples} 4 25165824"
        lines.extend(["ARENA 18 100663296 12582912 OVERLAP REJECTED", prefix,
                      f"RESTART 113 9 {tail}", "GROUP 3534 78 11 23000.000000 26000.000000 STALE REJECTED",
                      prefix, "VERIFIED STPP 3x32 DAMAGE REJECTED"])
        for r, order in enumerate(("STP", *ORDERS), -1):
            for slot, arm in enumerate(order):
                lines.extend([f"SENSOR {r} {slot} 1140 67", f"BLOCK {r} {slot} {arm} 32 192.000000 192.000001"])
        lines.extend(["PROTECTED 2 ROOTS 21 ENDPOINTS", f"PASS PUBLIC {d}"])
    lines.append("PASS SHARED DEVICE")
    report = dict(Trial.identity, trial="\n".join(lines), trial_stderr="", trial_seconds=76,
                  build="\n".join(builds))
    samples, _, scans, _, _ = parse(report)
    assert samples[538]["P"] == [6_000_001]*6 and scans[484][1] == 26_000_000_000
    def reject(**changes):
        try:
            parse({**report, **changes})
        except (RuntimeError, ValueError, StopIteration):
            return
        raise AssertionError("accepted malformed transcript")
    for i in range(len(lines)):
        reject(trial="\n".join(lines[:i]+lines[i+1:]))
    reject(trial=report["trial"].replace("STALE REJECTED", "STALE ACCEPTED", 1))
    reject(trial=report["trial"].replace("192.000001", "0.000000", 1))
    reject(trial=report["trial"].replace("192.000001", "nan", 1))
    reject(trial=report["trial"].replace("192.000001", "175.000000", 1))
    reject(build=report["build"].replace("64 registers", "63 registers", 1))
    reject(trial_seconds=40)
    reject(trial_stderr="failure")
    print("Transcript mutations rejected", len(lines)+7)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable receipt checks")
    self_test()
