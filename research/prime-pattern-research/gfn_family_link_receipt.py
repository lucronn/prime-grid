"""Validate the public compact-export and ordinary-comparison timing receipt."""

from math import ceil, floor
import re
from statistics import median

from gfn_family_shared_receipt import TIME, duration, resource
from gfn_t4 import require


KERNELS = (
    ("convert", "11family_link14convert_kernelE", 256, 1024),
    ("compare", "11family_link14compare_kernelE", 256, 1024),
)
ARMS = "CEUZ"
# The first row warms up all four operations and is excluded from pricing.
ORDERS = ("CEUZ", "CEZU", "EUCZ", "UZEC", "ZCUE", "ZCUE", "UZEC", "EUCZ", "CEZU")


def parse(report):
    from gfn_family_link_t4 import Trial

    for key, value in Trial.identity.items():
        require(report.get(key) == value and type(report[key]) is type(value), "device identity")
    require(all(type(d) is int for d in report["plans"]), "invalid plan")
    require(not report["trial_stderr"].strip(), "execution diagnostic")
    seconds = report["trial_seconds"]
    require(type(seconds) in (int, float) and 0 < seconds <= Trial.window, "invalid trial time")
    builds = report["build"].split("COMPILED ")
    require(len(builds) == 3 and not builds[0], "missing or extra builds")
    lines = iter(report["trial"].splitlines())

    def take(expected):
        require(next(lines, None) == expected, "expected "+expected)

    samples, resources, sensors = {}, {}, {}
    timed = 0
    calls = report["calls"]
    for d, listing in zip(report["plans"], builds[1:], strict=True):
        require(listing.startswith(f"{d}\n"), "wrong compiler order")
        take(f"DEVICE {d} Tesla T4 7.5 40")
        resources[d] = {}
        for spec in KERNELS:
            name = spec[0]
            registers, occupancy, local, stack, stores, loads = resource(lines, listing, spec)
            require(not any((local, stack, stores, loads)), name+" used local memory or spilled")
            require(registers * occupancy * 256 <= 65536, "impossible register occupancy")
            resources[d][name] = registers, occupancy
        take(f"VERIFIED {d} 2097152 WRAP BOTH ZERO MINUS_ONE DAMAGE REJECTED")
        samples[d] = {arm: [] for arm in ARMS}
        sensors[d] = []
        for trial_round, order in enumerate(ORDERS, -1):
            for slot, arm in enumerate(order):
                sensor = re.fullmatch(rf"SENSOR {trial_round} {slot} (\d+) (\d+)", next(lines, ""))
                require(sensor is not None, "missing or out-of-order sensor")
                mhz, temp = map(int, sensor.groups())
                require(0 < mhz < 3000 and 0 < temp < 120, "sensor out of range")
                sensors[d].append((mhz, temp))
                block = re.fullmatch(rf"BLOCK {trial_round} {slot} {arm} {calls} {TIME}",
                                     next(lines, ""))
                require(block is not None, "wrong arm, round, call count or timing")
                elapsed = duration(block[1])
                timed += elapsed
                if trial_round >= 0:
                    samples[d][arm].append((elapsed + calls - 1) // calls)
        take(f"PASS LINK {d}")
    take("PASS FAMILY LINK")
    require(next(lines, None) is None, "extra trial data")
    require(timed < seconds * 10**9, "more timings than execution")
    return samples, resources, sensors


def summarize(samples):
    """Use the worst plan for C and worst plan and arm for E, U or Z."""
    result = {}
    for mode, statistic in (("median", median), ("maximum", max)):
        prices = {(d, arm): ceil(statistic(values))
                  for d, plan in samples.items() for arm, values in plan.items()}
        convert = max(prices[d, "C"] for d in samples)
        compare = max(prices[d, arm] for d in samples for arm in "EUZ")
        result[mode] = convert, compare
    return result


def assess(report):
    import gfn_family_link_price as link
    import gfn_family_shared_device_price as device

    samples, resources, sensors = parse(report)
    for d, plan in samples.items():
        print("Plan, registers and occupancy, zero local, stack and spills", d, resources[d])
        print("Sensor ranges MHz and C", [(min(x), max(x)) for x in zip(*sensors[d])])
        for arm, values in plan.items():
            print(d, arm, "ns/call", *values, "median rounded up", ceil(median(values)),
                  "maximum", max(values))

    previous, scans = link.archived()
    scan_ns = max(complete for _, complete in scans.values())
    prices = summarize(samples)
    print("Historical individual T4-years and full scan ns", float(device.BOOKED), scan_ns)
    accepted = True
    for mode, basis in device.summarize(previous).items():
        rates = link.LocalRates(basis.square_ns, basis.product_ns, *prices[mode])
        bill = link.price(rates, scan_ns)
        excess, debit, _ = device.scan_cost(basis, scan_ns)
        print("Conditional", mode, "square and product ns", rates.square, rates.product)
        print("Full scan excess ns and debit T4-years", excess, round(float(debit), 6))
        link.report(rates, scan_ns)
        percent = 100 * bill.absolute[0] / device.BOOKED
        ratio = device.BOOKED / bill.grouped[1]
        print("  Historical minimum percent and speedup",
              floor(percent * 10**6) / 10**6, floor(ratio * 10**6) / 10**6)
        print("  Conversion ns last guaranteed saving and first non-saving vs historical",
              *link.crossings(rates.square, rates.product, rates.compare, scan_ns))
        accepted &= bill.matched[0] > 0 and bill.absolute[0] > 0
    print("Both conditional savings positive at median and maximum", accepted)
    return samples


def self_test():
    from gfn_family_link_t4 import Trial

    builds, lines = [], []
    for d, starts in ((484, (2, 4, 1, 3)), (538, (3, 2, 1, 1))):
        builds.append(f"COMPILED {d}")
        lines.append(f"DEVICE {d} Tesla T4 7.5 40")
        for name, token, threads, shared in KERNELS:
            lines.append(f"RESOURCE {name} {threads} 64 {shared} 0 4")
            builds.extend([f"Function properties for _ZN{token}",
                           "  0 bytes stack frame, 0 bytes spill stores, 0 bytes spill loads",
                           f"  Used 64 registers, {shared} bytes smem"])
        lines.append(f"VERIFIED {d} 2097152 WRAP BOTH ZERO MINUS_ONE DAMAGE REJECTED")
        for trial_round, order in enumerate(ORDERS, -1):
            for slot, arm in enumerate(order):
                # The slower warmup must never enter either statistic. The
                # maximum and median for each operation come from different plans.
                ns = starts[ARMS.index(arm)] * 10**6 + trial_round
                if trial_round == -1:
                    ns = 50_000_000
                elif trial_round == 7 and (d, arm) == (484, "C"):
                    ns = 5_000_000
                elif trial_round == 7 and (d, arm) == (538, "Z"):
                    ns = 6_000_000
                ms, fraction = divmod(8 * ns - 1, 10**6)
                lines.extend([f"SENSOR {trial_round} {slot} 1140 67",
                              f"BLOCK {trial_round} {slot} {arm} 8 {ms}.{fraction:06d}"])
        lines.append(f"PASS LINK {d}")
    lines.append("PASS FAMILY LINK")
    report = dict(Trial.identity, trial="\n".join(lines), trial_stderr="", trial_seconds=8,
                  build="\n".join(builds))
    samples, _, _ = parse(report)
    assert samples[538]["C"] == list(range(3_000_000, 3_000_008))
    assert summarize(samples) == {"median": (3_000_004, 4_000_004),
                                  "maximum": (5_000_000, 6_000_000)}
    rejected = 0

    def reject(**changes):
        nonlocal rejected
        try:
            parse({**report, **changes})
        except (RuntimeError, ValueError, StopIteration):
            rejected += 1
            return
        raise AssertionError("accepted malformed link transcript")

    for i in range(len(lines)):
        reject(trial="\n".join(lines[:i] + lines[i+1:]))
    for original, changed in (("DAMAGE REJECTED", "DAMAGE ACCEPTED"),
                              ("1024 0 4", "1024 4 4"), ("1024 0 4", "1024 0 5"),
                              ("1140 67", "0 67"), ("1140 67", "1140 120"),
                              ("399.999999", "nan"), ("399.999999", "0.000000"),
                              ("399.999999", "399.99999"), ("0 0 C 8", "0 0 Z 8"),
                              ("0 0 C 8", "0 0 C 7")):
        reject(trial=report["trial"].replace(original, changed, 1))
    for original, changed in (("64 registers", "63 registers"), ("1024 bytes smem", "0 bytes smem"),
                              ("0 bytes stack", "4 bytes stack"), ("0 bytes spill stores", "4 bytes spill stores"),
                              ("0 bytes spill loads", "4 bytes spill loads"), ("COMPILED 484", "COMPILED 538")):
        reject(build=report["build"].replace(original, changed, 1))
    reject(trial=report["trial"] + "\nPASS FAMILY LINK")
    reject(trial_seconds=1)
    reject(trial_seconds=float("nan"))
    reject(trial_stderr="failure")
    reject(calls=8.0)
    reject(plans=[484.0, 538])
    print("Link transcript mutations rejected", rejected)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable receipt checks")
    self_test()
