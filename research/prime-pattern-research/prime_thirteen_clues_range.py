"""Where the displayed minimum lists and whole bands first admit a rival."""
from collections import Counter
import json
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

from flint import ctx, fmpz
from gmpy2 import jacobi
import numpy as np

from prime_thirteen_clues import (
    CELLS, COLUMNS, CROSS, GRID, HERE, SPAN, STEP, YES, cell, check_domain,
    pattern_classes, project, restricted, rivals, unrestricted,
)
from prime_thirteen_clues_check import PERIOD, positive_mask, units

END = 1_000_000_000


def panels(classes):
    data = rivals(classes[0], 0)
    flips = (1 << cell(0, 11)) | (1 << cell(11, 0))
    other = rivals(classes[flips], flips)
    return [
        [unrestricted(data, classes)],
        restricted(data, other, classes, COLUMNS, False),
        restricted(data, other, classes, CROSS, True),
    ]


def independent(binary, residues, common):
    """Sieve common clues only, then factor all survivors and test every original yes."""
    header = f"{GRID-SPAN+1} {END-SPAN} {len(residues)} 2"
    inputs = [header, " ".join(map(str, residues))]
    for q in range(17, 1024, 2):
        if not fmpz(q).is_prime():
            continue
        rows = {i for i, d in common if jacobi(d*STEP, q) == -1}
        inputs.append(f"{q} {sum(1 << i for i in rows)}")
    output = run([binary], input="\n".join(inputs)+"\n", text=True,
                 stdout=PIPE, check=True)
    survivors = sorted(map(int, output.stdout.split()))
    assert len(survivors) == len(set(survivors))
    results = {}
    for a in survivors:
        assert GRID < a+SPAN <= END
        factors = [[int(q) for q, _ in fmpz(a+i*STEP).factor()] for i in range(13)]
        failed = {(i, j) for i, j in YES if any(
            pow(a+j*STEP, q//2, q) != 1 for q in factors[i])}
        results[a] = failed
    return results


def compare(choices, full, classes, higher, binary, residues):
    # Check the entire band as well, since it can detect rivals the shorter lists miss.
    arrays = choices + [full]
    common = set.intersection(*[{CELLS[cell(i, j)] for i, j in s} for s in arrays])
    exact = independent(binary, residues, common)
    keys = sorted({cell(i, j) for i, j in full})
    codes = project(higher, keys)
    first = []
    for clues in arrays:
        check_domain(clues, classes)
        bits = sum(1 << keys.index(k) for k in {cell(i, j) for i, j in clues})
        direct = higher[0][codes & bits == 0].tolist()
        verified = [a for a, failed in exact.items() if failed.isdisjoint(clues)]
        assert direct == verified and direct
        first.append(direct[0])
    print("First by concrete list", sorted(Counter(first[:-1]).items()))
    print("Full set first", first[-1])
    print("Furthest first, example", max(first[:-1]),
          [(i+1, j+1) for i, j in choices[first[:-1].index(max(first[:-1]))]])
    assert max(first[:-1]) == first[-1]
    a = first[-1]
    assert first[:-1].count(a) == {18: 1, 28: 8, 40: 21}[len(full)]
    if len(full) == 18:
        assert len(exact[a]) == 31
    composites = [i+1 for i in range(13) if not fmpz(a+i*STEP).is_prime()]
    print("Displayed first, composite positions", a, composites)
    return [a, composites]


def main():
    ctx.threads = 1
    classes = pattern_classes()
    lists = panels(classes)
    full = [lists[0][0], [(i, j) for i, j in YES if j+1 in COLUMNS],
            [(i, j) for i, j in YES if i+1 in CROSS or j+1 in CROSS]]
    table = np.zeros(PERIOD, dtype=np.uint32)
    for a in np.flatnonzero(np.gcd(np.arange(PERIOD), STEP) == 1):
        table[a] = positive_mask(int(a))
    residues = units(table, YES)
    assert residues.tolist() == classes[0]
    domain = rivals(classes[0], 0, END)
    higher = tuple(column[domain[0]+SPAN > GRID] for column in domain)
    print("New unit starts", len(higher[0]))
    with TemporaryDirectory() as directory:
        binary = Path(directory) / "check"
        run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
             HERE / "prime_thirteen_copies.cpp", "-o", binary], check=True)
        results = [compare(choices, band, classes, higher, binary, residues)
                   for choices, band in zip(lists, full, strict=True)]
    print("Boundary records", json.dumps(results))
    viewer = (HERE / "prime_thirteen_clues.html").read_text()
    records = json.loads(viewer.split("const examples = ", 1)[1].split(";", 1)[0])
    for entries, choices, result in zip(records, lists, results, strict=True):
        shown = [(i-1, j-1) for i, j, *_ in entries]
        assert any(shown == list(solution) for solution in choices)
        keys = [cell(i, j) for i, j in shown]
        first = int(higher[0][project(higher, keys) == 0][0])
        assert first == result[0]
    assert results == json.loads(viewer.split("const boundaries = ", 1)[1].split(";", 1)[0])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    main()
