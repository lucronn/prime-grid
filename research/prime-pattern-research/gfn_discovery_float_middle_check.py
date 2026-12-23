"""Independently read a frozen six-arm FP32/integer middle-stage T4 report."""

from contextlib import redirect_stdout
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation
from hashlib import sha256
import json
import re
from statistics import median


# Keep these independent of the driver's schedule generator and parser.
ORDERS = ("KSBTFI", "IFTBSK", "KSIBFT", "SBKTIF", "BTSFKI", "TFBISK", "FITKBS",
          "IKFSTB", "TIFBKS", "IBTSFK", "BSIKTF", "SKBFIT", "KFSTBI", "FTKISB")
MANIFEST = "60c74ddda6c4782039fcfe27122909ecaca70cdf147f24584557fd9b392e2d32"
COMMAND = ["nvcc", "-ccbin", "g++-13", "-std=c++17", "-O3", "--fmad=false", "-arch=sm_75",
           "-Xptxas=-v", "-o", "check", "gfn_discovery_float_middle.cu", "-ldl"]
# KERNEL label, mangled name fragment, threads, static shared, dynamic shared.
KERNELS = (
    ("K", "16folded_transform6detail6middleE", 256, 17408, 0),
    ("E", "16folded_transform6detail5eightE", 256, 17408, 0),
    ("FS", "9pair_onlyILb1E", 512, 32768, 0),
    ("FL", "9pair_onlyILb0E", 512, 32768, 0),
    ("BS", "8togetherILb1E", 768, 0, 50176),
    ("BL", "8togetherILb0E", 768, 0, 50176),
)
TICKS_PER_MS = 10**9  # The trial prints nine decimal places in milliseconds.


@dataclass(frozen=True)
class Layout:
    calibration: str
    manifest: str
    kernels: tuple
    success: str


MIDDLE = Layout("gfn-discovery-float-middle", MANIFEST, KERNELS, "PASS FLOAT MIDDLE")


def require(condition, why):
    if not condition:
        raise ValueError(why)


def build_checks(report, layout=MIDDLE):
    """Additional integrity checks. Match the frozen sources and compiler to the device."""
    require(report.get("calibration") == layout.calibration
            and report.get("order") == list(ORDERS), "wrong trial identity")
    source = json.dumps(report.get("source"), sort_keys=True).encode()
    require(sha256(source).hexdigest() == layout.manifest, "wrong source manifest")
    require(report.get("compiler") == "g++-13" and report.get("local_gmp") is False
            and report.get("command") == COMMAND, "unexpected float compilation")
    require("error" not in report and report.get("trial_stderr") == "", "worker error")
    elapsed = []
    for stage in ("version", "build", "trial"):
        require(report.get(stage+"_exit") == 0, "unsuccessful "+stage)
        try:
            seconds = Decimal(str(report.get(stage+"_seconds")))
        except InvalidOperation as exc:
            raise ValueError("bad "+stage+" time") from exc
        require(seconds.is_finite() and 0 < seconds <= 150, "bad "+stage+" time")
        elapsed.append(seconds)
    require(sum(elapsed) <= 150, "work exceeds 150-second window")

    build = report.get("build_stderr", "")
    entries = re.findall(r"Function properties for (\w+)\n"
                         r"\s*0 bytes stack frame, 0 bytes spill stores, 0 bytes spill loads\n"
                         r"[^\n]*Used (\d+) registers\b([^\n]*)", build)
    # Both experiments use the same six column and three comparison kernels.
    expected = len(layout.kernels)+9
    require(build.count("Function properties for ") == len(entries) == len({x[0] for x in entries}) == expected,
            f"expected {expected} distinct spill-free compiler entries")
    return entries, elapsed[-1]


def resources(lines, entries, kernels=KERNELS):
    readings = {}
    for label, symbol, threads, static, dynamic in kernels:
        matches = [(int(reg), details) for name, reg, details in entries if symbol in name]
        require(len(matches) == 1, "missing or ambiguous kernel "+label)
        (regs, info), = matches
        sizes = re.findall(r"(\d+) bytes smem\b", info)
        require((sizes or ["0"]) == [str(static)] and 0 < regs <= 255, "bad compiler data for "+label)
        # Turing rounds registers to 256 per warp. All use a full number
        # of four-warp groups. Check the launch limits against the reported occupancy.
        rounded = (regs+7)//8*8
        capacity = min(1024//threads, 65536//(threads*rounded), 65536//(static+dynamic))
        require(capacity >= (3 if threads == 256 else 1), "insufficient capacity for "+label)
        require(next(lines, "") == f"KERNEL {label} {regs} {static+dynamic} 0 {capacity}",
                "device and compiler resources disagree for "+label)
        readings[label] = regs, capacity
    print("Registers and resident blocks", readings)


def read(report, layout=MIDDLE):
    entries, duration = build_checks(report, layout)
    lines = iter(report.get("trial", "").splitlines())
    resources(lines, entries, layout.kernels)
    for expected in ("ORACLE K 23068672", "ORACLE FP 8388608", "DAMAGE 3"):
        require(next(lines, "") == expected, "missing control "+expected)
    groups, clocks, temperatures = [], [], []
    wall_ticks = 0
    for i, order in enumerate(ORDERS):
        group = {}
        for j, arm in enumerate(order):
            sensor = re.fullmatch(rf"SENSOR {i} {j} ([1-9]\d{{0,3}}) ([1-9]\d?)", next(lines, ""))
            require(sensor and int(sensor[1]) <= 2000, f"bad sensor at {i}/{j}")
            clocks.append(int(sensor[1]))
            temperatures.append(int(sensor[2]))
            sample = re.fullmatch(rf"SAMPLE {i} {j} {arm} 32 (\d{{1,6}}\.\d{{9}}) (\d{{1,6}}\.\d{{9}})",
                                  next(lines, ""))
            require(sample, f"bad sample at {i}/{j} {arm}")
            event, wall = (int(field.replace(".", "")) for field in sample.groups())
            require(event > 0 and wall > 0, "zero sample")
            # Additional diagnostic: the host interval encloses the two events.
            # Allow a 2% clock mismatch and retain all positive host overhead.
            require(100*event <= 102*wall, f"event exceeds host allowance at {i}/{j}")
            wall_ticks += wall
            group[arm] = event, wall
        if i >= 2:
            groups.append(group)
    require(list(lines) == [layout.success], "incomplete or extra results")
    # All host intervals, including both warmups, are serial and nonoverlapping.
    overhead = duration - Decimal(wall_ticks)/(1000*TICKS_PER_MS)
    require(overhead >= 0, "samples exceed trial time")
    print("SM MHz, Celsius ranges", min(clocks), max(clocks), min(temperatures), max(temperatures))
    print("Trial seconds outside all 84 host samples", overhead)
    return groups


def check(report, layout=MIDDLE):
    """Return each arm's frozen screen decision after receipt integrity checks."""
    return screen(read(report, layout))


def screen(groups):
    decisions = {}
    for arm in "BT":
        wins = sum(all(g[arm][clock] < g[ref][clock] for ref in "KS" for clock in (0, 1))
                   for g in groups)
        decisions[arm] = wins >= 10
        print(arm, "simultaneous wins of 12", wins)
    for clock, label in enumerate(("event", "wall")):
        totals = {a: sum(g[a][clock] for g in groups) for a in ORDERS[0]}
        print(label, "mean ms/pass", {a: v/(12*32*TICKS_PER_MS) for a, v in totals.items()})
        for arm in "BT":
            for ref in "KS":
                decisions[arm] &= totals[arm] < totals[ref]
                print(label, arm, "vs", ref, "pooled saving %", 100*(1-totals[arm]/totals[ref]))
        overlap = []
        for group in groups:
            fp, integer, both = (group[a][clock] for a in "FIB")
            overlap.append((fp+integer-both)/min(fp, integer))
        print(label, "apparent overlap min, median, max", min(overlap), median(overlap), max(overlap))
        for name, block in (("all", groups), ("early", groups[:6]), ("late", groups[6:])):
            costs = {a: sum(g[a][clock] for g in block) for a in ORDERS[0]}
            fp, integer = costs["F"], costs["I"]
            pooled = [Decimal(fp+integer-costs[a])/min(fp, integer) for a in "BKS"]
            print(label, name, "overlap %, observed B, needed for K and S",
                  *(round(100*x, 6) for x in pooled))
            print("B, T and ideal concurrent B vs K, time change %",
                  *(round(100*(Decimal(value)/costs["K"]-1), 6)
                    for value in (costs["B"], costs["T"], max(fp, integer))))
    print("Middle-stage screen", decisions)
    return decisions


def model_check(report):
    """Compare both mixed schedules against the entire static pressure envelope."""
    from fractions import Fraction as Q

    # The two separate control-only modes have different branch paths.
    # Use just the fully enabled B, T and K paths from the pinned build.
    with redirect_stdout(None):
        groups = read(report)
    for arm, rows, extra in (("B", 8, 0), ("T", 5, 39)):
        ratios = []
        for t in (0, 1):
            control = Q(141, 2)*(1163+280*t)
            # Zero overlap maximizes the charged work. FP+integer
            # dominates the half-visit branch on both paths.
            both_fp = 2*(1612+2020+390+391+190*t)
            ordinary = 2*40+rows*(1182+293*t)
            mixed = Q(13, 2)*(both_fp+ordinary)+Q(extra, 2)*(1180+286*t)
            ratios.append(mixed/control)
        # A ratio of affine functions with positive denominator has
        # its maximum at an endpoint. Check both clocks against it.
        print(arm, "static maximum time ratio", max(ratios), float(max(ratios)))
        for j in (0, 1):
            observed = Q(sum(g[arm][j] for g in groups), sum(g["K"][j] for g in groups))
            print("Observed ratio and excess over model maximum %",
                  float(observed), float(100*(observed/max(ratios)-1)))
            assert observed > max(ratios)


def fixture(layout=MIDDLE, trial=None):
    if trial is None:
        from gfn_discovery_float_middle_t4 import Trial as trial

    source = {k: sha256(v.encode()).hexdigest() for k, v in trial.payload().items()}
    build, lines = [], []
    for label, symbol, threads, static, dynamic in layout.kernels:
        active = 3 if threads == 256 else 1
        lines.append(f"KERNEL {label} 80 {static+dynamic} 0 {active}")
        build.append((symbol, static))
    build.extend((f"other{i}", 0) for i in range(9))
    log = "\n".join(f"Function properties for _ZN{symbol}\n"
                    "    0 bytes stack frame, 0 bytes spill stores, 0 bytes spill loads\n"
                    f"ptxas info    : Used 80 registers, {static} bytes smem"
                    for symbol, static in build)
    lines.extend(("ORACLE K 23068672", "ORACLE FP 8388608", "DAMAGE 3"))
    costs = dict(K=20, S=20, B=19, T=21, F=12, I=14)
    for i, order in enumerate(ORDERS):
        for j, arm in enumerate(order):
            lines.append(f"SENSOR {i} {j} 855 75")
            lines.append(f"SAMPLE {i} {j} {arm} 32 {costs[arm]:.9f} {costs[arm]:.9f}")
    lines.append(trial.success)
    return dict(calibration=trial.name, order=trial.identity["order"], source=source,
                command=trial.build("g++-13", False), compiler="g++-13", local_gmp=False,
                build_stderr=log, version_exit=0, build_exit=0, trial_exit=0,
                version_seconds=.1, build_seconds=10, trial_seconds=3, trial_stderr="",
                trial="\n".join(lines)+"\n")


def self_test(layout=MIDDLE, trial=None):
    sample = fixture(layout, trial)
    output = sample["trial"]
    bl_size = next(static+dynamic for name, _, _, static, dynamic in layout.kernels if name == "BL")
    damaged = [dict(trial_seconds=1), dict(build_seconds=148), dict(trial_stderr="error"),
               dict(order=list(reversed(ORDERS))), dict(source={}), dict(command=COMMAND[:-1])]
    for key, old, new in (
        ("build_stderr", "0 bytes spill loads", "4 bytes spill loads"),
        ("build_stderr", "Used 80 registers", "Used 79 registers"),
        ("trial", "KERNEL K 80 17408 0 3", "KERNEL K 80 17408 0 2"),
        ("trial", f"BL 80 {bl_size} 0 1", f"BL 80 {bl_size} 8 1"),
        ("trial", "ORACLE K 23068672", "ORACLE K 23068671"),
        ("trial", "ORACLE FP 8388608", "ORACLE FP 0"),
        ("trial", "DAMAGE 3", "DAMAGE 2"),
        ("trial", "SENSOR 1 5 855", "SENSOR 1 5 0"),
        ("trial", "SENSOR 13 5 855 75", "SENSOR 13 5 855 100"),
        ("trial", "SAMPLE 2 3 B 32", "SAMPLE 2 3 T 32"),
        ("trial", "SAMPLE 0 0 K 32", "SAMPLE 0 0 K 31"),
        ("trial", "20.000000000 20.", "NaN 20."),
        ("trial", "20.000000000 20.", "21.000000000 20."),
        ("trial", layout.success, layout.success+"\ntrailing"),
    ):
        assert old in sample[key]
        damaged.append({key: sample[key].replace(old, new, 1)})

    def changed(*cases):
        text = output
        for rounds, arm, event, wall in cases:
            for i in rounds:
                prefix = f"SAMPLE {i} {ORDERS[i].index(arm)} {arm} 32 "
                text, count = re.subn(prefix+".*", prefix+f"{event:.9f} {wall:.9f}", text)
                assert count == 1
        return check(dict(sample, trial=text), layout)

    with redirect_stdout(None):
        assert check(sample, layout) == {"B": True, "T": False}
        assert changed((range(2, 14), "T", 18, 18)) == {"B": True, "T": True}
        # Each separate control comparison wins ten times, only eight coincide.
        assert not changed(((2, 3), "K", 18, 18), ((4, 5), "S", 18, 18))["B"]
        # Each clock separately wins ten times, only eight coincide.
        assert not changed(((2, 3), "B", 20, 19.9), ((4, 5), "B", 19, 20))["B"]
        # Ten strict joint wins suffice only if all four totals improve.
        assert changed(((2, 3), "B", 20, 20), ((0, 1), "B", 60, 60))["B"]
        assert not changed(((2, 3), "B", 20, 25))["B"]
        assert not changed(((2, 3, 4), "B", 20, 20))["B"]
        for delta in damaged:
            try:
                check(dict(sample, **delta), layout)
            except ValueError:
                continue
            raise AssertionError("accepted broken "+next(iter(delta)))
    print("Seven screening cases passed, damaged receipts rejected", len(damaged))
    return sample


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable synthetic checks")
    self_test()
    from mersenne_guarded_replay import RACE
    from gfn_discovery_float_middle_t4 import Trial
    import gfn_t4

    run = RACE/("cuda-"+Trial.name)/"0fba500411294592a9203e01261e6459"
    raw = (run/"report.json").read_bytes()
    assert sha256(raw).hexdigest() == "fb5494ad7ffe52fbb4b6cec7dc4a35d677258eca98707dbb5ef68801388dcff7"
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(run, gfn_t4.supervisor(Trial))
    assert check(report) == {"B": False, "T": False}
    model_check(report)
