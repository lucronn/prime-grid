"""Paired arithmetic timings for the two grouped five-field implementations."""

from collections import Counter
from math import prod
from pathlib import Path
from random import Random
from statistics import median
from subprocess import run

from prime_norm_window_wheel_quarticfused import ORDER, ROWS, cases, channel, fixtures, process, q, scan


PROGRAM = Path("/tmp")/Path(__file__).stem


def third(row):
    return prod((~p % 2**64) >> 32 for p, roots in row[:3])


def report(label, timings):
    print("signed row, F3, bits", label[1], label[0], label[0].bit_length())
    print("M4 loop ms direct, short grouped, wide grouped")
    for row in timings:
        print(*(round(x, 4) for x in row))
    direct, short, wide = zip(*timings)
    print("medians", *(round(median(a), 6) for a in (direct, short, wide)))
    for name, results in (("short", short), ("wide", wide)):
        delta = [a-b for a, b in zip(results, direct)]
        print(name, "median ms delta, pooled saving %, wins",
              round(median(delta), 6), round(100*(1-sum(results)/sum(direct)), 5),
              sum(z < 0 for z in delta))


def replay():
    # Match the earlier study's random stream up to and including both controls.
    rng = Random(20261220384)
    stats = Counter()
    rows = scan(ORDER, ROWS, 5, -1, range(80000))
    controls, control_truth = [], []
    for width, size in ((27, 2), (64, 3)):
        fields = q.split_catalog(width, [239], count=size, attempts=12000, limit=512)[239]
        data, answers = cases(fields, 239, rng, Counter())
        controls.extend(data)
        control_truth.extend(answers)
    labels = [(third(row), key) for key, row in rows.items()]
    selected = min(labels), max(labels)
    assert selected[0][0].bit_length() != selected[1][0].bit_length()
    timed = {}
    total = 0
    payload, expected = [], []
    for index, (key, row) in enumerate(sorted(rows.items()), 1):
        channel(row, *key, rng)
        data, answers = fixtures(row, rng, stats)
        total += len(answers)
        label = third(row), key
        if label in selected:
            timed[label] = data, answers
        payload.extend(data)
        expected.extend(answers)
        if index == len(rows) or index%40 == 0:
            process(payload, expected, False, program=PROGRAM, groups=True)
            payload.clear()
            expected.clear()
    assert total == 37524
    print("grouped and direct fixtures per build", total)
    for label in selected:
        payload, expected = timed[label]
        report(label, process(payload, expected, True, program=PROGRAM, groups=True))

    # Preserve the old benchmark modes in the same executable.
    data = "\n".join(" ".join(map(str, row)) for row in controls)+"\n"
    check = run([str(PROGRAM), "paired"], input=data, text=True, capture_output=True,
                check=True, timeout=12)
    lines = check.stdout.splitlines()
    assert len(lines) == len(control_truth)+12
    assert all(line.startswith("timing ") for line in lines[-12:])
    assert [list(map(int, line.split())) for line in lines[:-12]] == control_truth
    print("prior paired input matches", len(control_truth))
    process(controls+payload, control_truth+expected, True, program=PROGRAM)


if __name__ == "__main__":
    replay()
