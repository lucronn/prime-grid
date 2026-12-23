"""Replay the nearest-word error bounds and audit them by direct small walks."""

from fractions import Fraction
import json
from math import ceil, lcm
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent
UNIT = 1 << 50
PPB = 1_000_000_000
PLANS = (
    # Calls, sign accuracy (percent), templates/call, radius in x times J, cutoff.
    (120, 65, 3, 1, 45),
    (128, 65, 3, 1, 48),
    (160, 65, 4, 1, 62),
    (192, 65, 4, 1, 75),
    (224, 65, 4, 1, 88),
    (256, 65, 4, 1, 101),
    (320, 65, 5, 1, 128),
    (336, 60, 4, 1, 139),
    (384, 60, 4, 1, 160),
    (448, 60, 5, 1, 188),
    (512, 60, 6, 1, 216),
    (640, 60, 7, 1, 273),
)
ROBUST_PLANS = (
    (144, 65, 8, 1, 54),
    (192, 65, 6, 1, 74),
    (256, 65, 6, 1, 101),
    (320, 65, 6, 1, 128),
    (416, 60, 7, 1, 174),
    (512, 60, 7, 1, 216),
)


def evaluate(executable, plan, robust=False):
    calls, accuracy, ratio, radius, cutoff = plan
    command = [executable, *map(str, plan), str(int(robust))]
    output = subprocess.check_output(command, text=True)
    cells, discarded, tail, error = map(int, output.split())
    assert cells <= 1 + calls * (calls + 1) // 2
    # All production moduli exceed 2^300. Account for the folded grid, and
    # count the zero draw as a possible failure regardless of its actual score.
    prime = 1 - Fraction(error, UNIT) - Fraction(4 * cells + 1, 1 << 300)
    eps = Fraction(radius, 2*calls)
    composite = Fraction(1, 2) + 4*eps - 8*eps**2 + Fraction(1, 10**8)
    return dict(calls=calls, accuracy=accuracy, templates=ratio*calls,
                tolerance=str(eps), cutoff=cutoff, cells=cells,
                discarded_units=discarded, tail_units=tail, error_units=error,
                prime_floor_ppb=int(max(0, prime) * PPB),
                composite_ceiling_ppb=ceil(composite * PPB))


def sign_word(x, calls):
    word = 0
    for j in range(1, calls + 1):
        if int(j * x + Fraction(1, 2)) % 2:
            word |= 1 << (j-1)
    return word


def direct_check(executable, plan, robust):
    """Enumerate every noisy word. No probability recurrence is used here."""
    calls, accuracy, ratio, radius, cutoff = plan
    size = calls * ratio
    centers = [Fraction(2*i + 1, 2*size) for i in range(size)]
    words = [sign_word(center, calls) for center in centers]
    cuts = sorted({Fraction(0), Fraction(1)} | {
        Fraction(2*i + 1, 2*j) for j in range(1, calls+1) for i in range(j)
    })
    distances = [[(y ^ word).bit_count() for word in words] for y in range(1 << calls)]
    weights = [accuracy**(calls-e) * (100-accuracy)**e for e in range(calls+1)]
    common = lcm(*range(1, size+1))
    exact = actual = Fraction(0)
    for left, right in zip(cuts, cuts[1:]):
        source = sign_word((left + right) / 2, calls)
        safe = [max(abs(left-c), abs(right-c)) <= Fraction(radius, calls) for c in centers]
        valid = [i for i, ok in enumerate(safe) if ok]
        ref = min(valid, key=distances[source].__getitem__) if valid else None
        excluded = ref is None or distances[source][ref] > min(24, calls // 8)
        raw_loss = union = 0
        for y, row in enumerate(distances):
            weight = weights[(y ^ source).bit_count()]
            best = min(row)
            far = [d for d, ok in zip(row, safe) if not ok]
            raw_loss += weight * far.count(best) * (common // row.count(best))
            if excluded:
                union += 2 * weight
                continue
            if robust:
                # Retain the noisy word on matching positions. Force it to
                # agree with the true word on all reference mismatches.
                mismatches = source ^ words[ref]
                if (y ^ source) & mismatches:
                    continue
                count = mismatches.bit_count()
                weight = weight * 100**count // accuracy**count
            if row[ref] > cutoff:
                union += 2 * weight
            else:
                strict = sum(d < row[ref] for d in far)
                union += weight * (2 * strict + far.count(row[ref]))
        exact += (right - left) * min(1, Fraction(union, 2 * 100**calls))
        actual += (right - left) * Fraction(raw_loss, common * 100**calls)
    saved = evaluate(executable, plan, robust)
    rounded = Fraction(saved["error_units"], UNIT)
    assert saved["cells"] == len(cuts) - 1
    assert actual <= exact <= rounded < exact + Fraction(1, 10**10) < 1
    return dict(plan=plan, robust=robust, transcripts=(len(cuts)-1) * (1 << calls),
                far_choice=str(actual), union_bound=str(exact))


def main():
    with TemporaryDirectory() as folder:
        binary = Path(folder) / "word_bound"
        subprocess.run(["c++", "-std=c++17", "-O3", HERE / "root_word.cpp",
                        "-o", binary], check=True)
        controls = [direct_check(binary, plan, robust) for plan in (
            (8, 65, 3, 1, 1), (9, 60, 4, 2, 2), (10, 85, 5, 1, 2)
        ) for robust in (False, True)]
        print(sum(row["transcripts"] for row in controls), "small transcripts checked")
        results = [evaluate(binary, plan) for plan in PLANS]
        robust_results = [evaluate(binary, plan, True) for plan in ROBUST_PLANS]
    for row in results + robust_results:
        prime = row["prime_floor_ppb"]
        composite = row["composite_ceiling_ppb"]
        assert prime > composite
        print(f"{row['accuracy']}% × {row['calls']} probes, "
              f"prime >= {prime/PPB:.7%}, composite <= {composite/PPB:.7%}")
    record = dict(units=UNIT, controls=controls, bounds=results, robust_bounds=robust_results)
    with TemporaryDirectory(dir=HERE) as directory:
        temporary = Path(directory) / "root_word.json"
        temporary.write_text(json.dumps(record, indent=2) + "\n")
        temporary.replace(HERE / "root_word.json")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    main()
