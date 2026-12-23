"""Audit the saved GPU logs and replay modular spot checks with Python integers."""

import gzip
import hashlib
import json
import math
import re
from pathlib import Path


P = 344700023
STRIDE = 4620
LIVE_CLASSES = 960
BAND_START = ((1 << 76) - 2) // (2 * P) + 1
BAND_END = ((1 << 77) - 2) // (2 * P)
RECORD = Path(__file__).with_suffix(".json.gz")

# Each tuple gives the aligned base, the number of k in one residue class,
# and the number of consecutive admissible classes the host actually completed.
RUNS = {
    "bounded": (109599446889240, 24576, 960),
    "sparse": (109599560430360, 23592960, 24),
    "sweep1": (109708559905560, 9437184, 960),
    "sweep2": (109752159695640, 9437184, 960),
    "large": (109795759485720, 100663296, 160),
}
CONTROLS = {
    51027377: 77850684812475802805663,
    50292533: 85758208181118726010279,
    51084851: 86124295187843195269913,
    53084827: 112448968016327722795751,
    53113309: 144566016021914953546103,
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def eligible(p, k):
    q = 2 * p * k + 1
    return q % 8 in (1, 7) and math.gcd(q, 3 * 5 * 7 * 11) == 1


def spot_checks(name, base, per_class, classes):
    if name == "bounded":
        return 0  # This interval has a separate exhaustive CPU replay.
    if len(classes) == LIVE_CLASSES:
        width = per_class * STRIDE
        ks = (base + i + j for i in (0, width // 2, width - 2048) for j in range(2048))
    else:
        ks = (base + c + STRIDE * (i + j) for c in classes
              for i in (0, per_class // 2, per_class - 32) for j in range(32))
    checked = 0
    for k in ks:
        require(pow(2, P, 2 * P * k + 1) != 1, f"{name} contains a divisor at k={k}")
        checked += 1
    return checked


def main():
    record = json.loads(gzip.decompress(RECORD.read_bytes()))
    for name, run in record["runs"].items():
        digest = hashlib.sha256(run["stdout"].encode()).hexdigest()
        require(digest == run["stdout_sha256"], f"{name} log digest mismatch")
    stock = record["runs"]["stock"]["stdout"]
    require(re.search(r"successful tests\s+30\b", stock) and "self-test PASSED!" in stock,
            "stock startup self-test")

    for p, q in CONTROLS.items():
        require(q.bit_length() == 77 and (q - 1) % (2 * p) == 0 and pow(2, p, q) == 1,
                f"invalid positive control for M{p}")

    total_spots = 0
    previous_upper = BAND_START - 1
    scaled_count = scaled_time = 0
    for name, (base, per_class, count) in RUNS.items():
        run = record["runs"][name]
        log = run["stdout"]
        upper = base + per_class * STRIDE - 1
        require(base % STRIDE == 0 and previous_upper < base <= upper <= BAND_END,
                f"{name} overlaps a prior range or crosses the band boundary")
        previous_upper = upper
        require(run["exit"] == 0 and "Apple M4 (Apple)" in log and
                'Using GPU kernel "cl_barrett15_82_gs_2"' in log and "self-test PASSED!" in log,
                f"{name} GPU or self-test")
        expected_controls = ([51027377, 50292533, 51084851] if name in ("bounded", "sparse")
                             else [51027377, 53084827, 53113309])
        tested = list(map(int, re.findall(r"test case \d+/3 \(M(\d+)\[76-77\]\)", log)))
        require(tested == expected_controls, f"{name} positive control list")
        if name == "bounded":
            require(f"bounded probe k={base}..{upper} stride=1, 24576 k per class" in log,
                    "bounded interval disagrees with log")
        else:
            require(f"bounded probe base={base} upper={upper} stride={STRIDE} "
                    f"k_per_class={per_class} live_classes={count}" in log,
                    f"{name} bounds disagree with log")
        classes = [c for c in range(STRIDE) if eligible(P, base + c)]
        require(len(classes) == LIVE_CLASSES, f"{name} wheel")
        completed = [(int(c), int(n)) for c, n in
                     re.findall(r"bounded class complete c=(\d+) factors=(\d+)", log)]
        require(completed == [(c, 0) for c in classes[:count]], f"{name} class coverage")
        if count == LIVE_CLASSES:
            end = re.search(r"bounded interval complete classes=960 factors=0 wall_us=(\d+)", log)
            require(end, f"{name} completion marker")
            microseconds = int(end.group(1))
        else:
            require(f"bounded sparse sample complete classes={count} factors=0" in log,
                    f"{name} completion marker")
            microseconds = int(re.findall(r"elapsed_us=(\d+)", log)[-1])
        total_spots += spot_checks(name, base, per_class, classes[:count])
        equivalents = per_class * STRIDE * count // LIVE_CLASSES
        if name in ("large", "sweep1", "sweep2"):
            scaled_count += equivalents
            scaled_time += microseconds
        print(f"{name}: {count} completed classes, {per_class:,} k/class, "
              f"{microseconds / 1e6:.6f} s, no reported factor")

    band_size = BAND_END - BAND_START + 1
    rate = scaled_count * 1e6 / scaled_time
    print(f"CPU modular spot checks: {total_spots:,}, no divisor")
    print(f"scale trial-factoring time: {scaled_time / 1e6:.6f} s")
    print(f"scale raw-equivalent rate: {rate:,.0f} k/s")
    print(f"full-band projection: {band_size / rate / 3600:.2f} hours")


if __name__ == "__main__":
    main()
