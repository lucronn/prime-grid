"""Six resident FFT3161 plans on one 11M T4 trajectory with matched order."""

from collections import Counter
import json
import re
from statistics import mean, median

from mersenne_direct_t4 import EXPONENT, GAPS, PLANS, REGISTERS, SPACING, parse, price
from mersenne_direct_t4 import REPORT_SHA256 as DIRECT_SHA256
from mersenne_guarded_replay import RACE, digest
from mersenne_native_build import _change
from mersenne_proof_power import DAY, proof_points, service
from mersenne_rader11 import patch as rader
from mersenne_width_order import patch as width_order
from mersenne_winograd_t4 import middle_switch, variant_driver


REPORT_SHA256 = "8c9c514c14b8eceee1901f0e0a43919a065800002aebdec122f0b8c397a6f522"
NAMES = ("stock", "rader", "width", "rader+width", "direct8", "direct8+width")
# Rader, width-side order, direct stores (eight columns without local transpose).
OPTIONS = ((0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 0), (0, 0, 1), (0, 1, 1))
CONFIGS = (PLANS[1],)*len(OPTIONS)
CHUNK = 128
CHECKS = ((), (), (), tuple(reversed(range(len(OPTIONS)))))


def schedule():
    """Each 12-round window balances position, quadratic drift and within-row carryover."""
    for labels in ("012345", "204531", "345012", "315042"):
        for k in (*range(6), *reversed(range(6))):
            yield tuple(int(labels[(s+k) % 6]) for s in (0, 1, 5, 2, 4, 3))


ORDERS = tuple(schedule())


def check_schedule():
    assert CONFIGS[0] == (11, 0, 2, 0) and len(ORDERS)*CHUNK == GAPS*SPACING
    arms = list(range(6))
    assert all(sorted(row) == arms for row in ORDERS)
    for first in range(0, len(ORDERS), 12):
        rows = ORDERS[first:first+12]
        directed = Counter((a, b) for row in rows for a, b in zip(row, row[1:]))
        assert len(directed) == 30 and set(directed.values()) == {2}
        for column in zip(*rows):
            assert sorted(column) == sorted(arms*2)
        times = [[6*j+row.index(i) for j, row in enumerate(rows)] for i in arms]
        for degree in (1, 2):
            assert len({sum(z**degree for z in series) for series in times}) == 1
    for slots in zip(*ORDERS[7::8]):
        assert sorted(slots) == arms


def eleven_driver(source, src, driver, matrix):
    check_schedule()
    cl = src / "cl"
    for name, code in width_order(cl, paired=True).items():
        (cl / name).write_text(code)
    fft = cl / "fft11.cl"
    fft.write_text(rader(fft.read_text(), paired=True))
    middle_switch(src, "RADER11")
    hidden = "initializer_list<string> const hiddenKeys = {"
    _change(src / "Gpu.cpp", hidden, hidden + '\n                              "REORDER_LINES",')
    # Both directions, the carry and the standalone width passes need the same row order.
    flags = r"""constexpr unsigned options[][3] = {
            @OPTIONS@
        };
        const auto& opt = options[variant];
        flags.emplace_back("RADER11", std::to_string(opt[0]));
        flags.emplace_back("REORDER_LINES", std::to_string(opt[1]));
        for (auto name : {"IN_SIZEX", "OUT_SIZEX"})
            flags.emplace_back(name, opt[2] ? "8" : "16");
        for (auto name : {"MIDDLE_IN_LDS_TRANSPOSE", "MIDDLE_OUT_LDS_TRANSPOSE"})
            flags.emplace_back(name, opt[2] ? "0" : "1");""".replace("@OPTIONS@", matrix(OPTIONS))
    # Keep the historical three register checksums but execute only the ordinary final row.
    edits = {
        "chunk = 256": f"chunk = {CHUNK}",
        "step % 64": "step % 32",
        "step/64": "step/32",
        "prepare(plans[i], shared)": "prepare(plans[i], shared, i)",
        "@ORDER@": matrix(ORDERS),
        "@CHECKS@": matrix([CHECKS[3]]),
        "std::size(checks) == 4": "std::size(checks) == 1",
        "verifyRow(i, row,": "verifyRow(i, 3,",
    }
    for old, new in edits.items():
        if driver.count(old) != 1:
            raise ValueError("unexpected direct driver at " + old)
        driver = driver.replace(old, new)
    return variant_driver(source, driver, CONFIGS, flags)


def validate_images(log):
    images = []
    for i, warm in enumerate(log.split("WARM ")[1:]):
        r, w, direct = OPTIONS[i]
        config, = [line.split("config: ")[1] for line in warm.splitlines() if "config: " in line]
        flags = dict(item[2:].split("=", 1) for item in config.split())
        required = {"INPLACE": 0, "WMUL": 2, "MULTI_Q": 0, "REORDER_LINES": w}
        for side in ("IN", "OUT"):
            required[side + "_SIZEX"] = 8 if direct else 16
            required[f"MIDDLE_{side}_LDS_TRANSPOSE"] = 1-direct
        if any(flags.get(k) != str(v) for k, v in required.items()):
            raise ValueError("compiler config mismatch for " + NAMES[i])
        codes = {}
        for line in warm.splitlines():
            if line.startswith("PTX "):
                _, flag, name, size, fingerprint = line.split()
                if (flag != str(r) or name in codes or int(size) < 1024
                        or not re.fullmatch("[0-9a-f]{16}", fingerprint)):
                    raise ValueError("incorrect PTX flags or fingerprints")
                codes[name] = fingerprint
        if set(codes) != {"fftMiddleInGF61", "fftMiddleOutGF61"}:
            raise ValueError("missing middle kernel")
        images.append(codes)
        resources = {}
        for line in warm.splitlines():
            if line.startswith("KERNEL "):
                _, _, name, regs, local, shared, threads = line.split()
                resources[name] = tuple(map(int, (regs, local, shared, threads)))
        for name in ("in31", "out31", "in61", "out61"):
            regs, local, shared, threads = resources[name]
            if threads != 128 or (shared == 0) != bool(direct):
                raise ValueError("unexpected tile resources")
        print(NAMES[i], "registers/local", *(f"{k}={resources[k][0]}/{resources[k][1]}"
              for k in ("carry", "in31", "out31", "in61", "out61")))
    for a, b in ((0, 1), (2, 3), (0, 2), (1, 3), (4, 5)):
        if any(images[a][name] == images[b][name] for name in images[a]):
            raise ValueError("unchanged PTX in " + NAMES[b])


def cost(data, i, *, full, selection=None):
    # The only final row executed is row 3. The extra two accumulators are diagnostics.
    return price(data, i, full=full, rows=(0,), selection=selection, chunk=CHUNK)/1000


def contrast(blocks, a, b):
    """Pooled main time is primary. Timing windows and order are sensitivity checks."""
    baseline = [r[0] for r in blocks[a]]
    changed = [r[0] for r in blocks[b]]
    ratios = [1 - y/x for x, y in zip(baseline, changed, strict=True)]

    def saving(indices):
        return 1 - sum(changed[j] for j in indices)/sum(baseline[j] for j in indices)

    leads = [row.index(a) < row.index(b) for row in ORDERS]
    by_order = [saving([j for j, f in enumerate(leads) if f == lead]) for lead in (True, False)]
    windows = [saving(range(j, j+12)) for j in range(0, 48, 12)]
    interior = saving([j for j in range(48) if 1 <= j % 8 <= 6])
    result = saving(range(48))
    print(f"{NAMES[a]} to {NAMES[b]} main {result:.5%} ({1/(1-result):.6f}x), "
          f"median {median(ratios):.5%}, wins {sum(v > 0 for v in ratios)}/48, interior {interior:.4%}")
    print("windows", *(f"{v:.4%}" for v in windows), "by lead", *(f"{v:.4%}" for v in by_order))


def verify_eleven(report):
    check_schedule()
    trial, = report["trials"]
    if trial["mode"] != "eleven" or trial["size"] != 11 or trial["guard"]:
        raise ValueError("incorrect 11M comparison")
    earlier = RACE / "cuda-389151821-direct" / "report.json"
    if digest(earlier) != DIRECT_SHA256:
        raise ValueError("reference report changed")
    expected = json.loads(earlier.read_bytes())["direct_hashes"]
    if set(expected) != set(REGISTERS) or report["direct_hashes"] != expected:
        raise ValueError("historical register mismatch")
    data = parse(trial["log"], plans=CONFIGS, orders=ORDERS, checks_order=CHECKS, chunk=CHUNK)
    validate_images(trial["log"])
    print("PASS GMP, all six archived registers, six ordinary checks and device variants")
    blocks = data[1]
    for i, samples in enumerate(blocks):
        mhz = [v for row in samples for v in row[3:7]]
        print(f"{NAMES[i]} main ms/step {mean(r[0] for r in samples)/CHUNK:.6f}, "
              f"SM MHz {mean(mhz):.1f} ({min(mhz)}-{max(mhz)})")
    for a, b in ((0, 1), (0, 2), (0, 3), (0, 4), (0, 5), (2, 3), (1, 3), (4, 5), (2, 5)):
        contrast(blocks, a, b)
    counts = (proof_points(EXPONENT, 10)[0], 1013, 7)
    proof, cpu = service(10, counts, 0, mean(r[0] for r in blocks[0])/CHUNK/1000, .7898870833)
    cpu += 11*(196.405363191-180)
    print(f"common native proof and serial replay seconds {proof:.4f} {cpu:.4f}")
    for i, name in enumerate(NAMES):
        active = cost(data, i, full=False)
        span = cost(data, i, full=True)
        days = (1024*span + proof + cpu)/DAY
        print(f"{name} measured {active:.6f} s, projected span {span:.6f} s, serial {days:.6f} days")
    return data
