"""Independently replay both quartic signs before applying the witness gate."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory


BIN = 4096
BINS = 53
PROBES = (0, 26, 52)


def check(widths, tf17, tf18):
    """Check all TF17 bins and three complete TF18 bins per signed row."""
    keys = [(v, s) for v in range(-239, 240) if v not in (-3, -2, -1, 0, 2)
            for s in (-1, 1) if (v+s) % 3 in (0, 2)]
    if not set(keys) == widths.keys() == tf17.keys() == tf18.keys():
        raise ValueError("Expected both complete quartic cohorts before Jacobi filtering")
    lines = [str(len(keys))]
    for key in keys:
        v, s = key
        width = widths[key]
        if not 0 <= width <= BIN*BINS or len(tf17[key]) != BINS or len(tf18[key]) != BINS:
            raise ValueError(f"Invalid width or bin count for {key}")
        for j, (low, high) in enumerate(zip(tf17[key], tf18[key], strict=True)):
            available = min(BIN, max(0, width-j*BIN))
            if not 0 <= high <= low <= available:
                raise ValueError(f"Invalid TF17/TF18 counts for {key} bin {j}")
        lines.append(f"{v} {s} {width}")

    with TemporaryDirectory(prefix="quartic-dualcheck-") as tmp:
        exe = Path(tmp)/"check"
        run(["cc", "-std=c11", "-O3", "-Wall", "-Wextra", "-Werror",
             Path(__file__).with_suffix(".c"), "-o", exe], check=True)
        result = run([exe], input="\n".join(lines)+"\n", stdout=-1, text=True, check=True)
    records = result.stdout.splitlines()
    if len(records) != 2*len(keys):
        raise RuntimeError("Incomplete independent quartic sieve")
    for group, (depth, counts, bins) in enumerate(((17, tf17, range(BINS)), (18, tf18, PROBES))):
        totals = [0, 0]
        for i, key in enumerate(keys):
            stage, position, *values = map(int, records[group*len(keys)+i].split())
            if (stage, position) != (depth, i):
                raise RuntimeError("Unexpected independent sieve row")
            for j, value in zip(bins, values, strict=True):
                if value != counts[key][j]:
                    raise ValueError(f"TF{depth} mismatch at {key} bin {j}, "
                                     f"independent {value}, supplied {counts[key][j]}")
            totals[(sum(key) % 3) == 2] += sum(values)
        print(f"Independent TF{depth} row bins, original and second-sign survivors",
              len(keys)*len(bins), *totals)
    return True
