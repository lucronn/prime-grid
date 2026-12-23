"""Check a 13 by 13 prime CSV or all 178 embedded boards independently of the construction."""

import argparse
from collections import Counter
import csv
import json
from math import isqrt
from pathlib import Path


SIZE = 13
BOARD_COUNT = 178
FIRST = 14_933_623
LAST = 15_293_983
STEP = 30_030
CENTER = (FIRST + LAST) // 2
DIAGONAL = tuple(range(FIRST, LAST + 1, STEP))


def sieve():
    """Strike multiples in the closed interval, including both endpoints."""
    flags = bytearray([1]) * (LAST - FIRST + 1)
    for divisor in range(2, isqrt(LAST) + 1):
        start = (-FIRST) % divisor
        flags[start::divisor] = bytes(1 + (LAST - FIRST - start) // divisor)
    return flags


def read_board(path):
    with path.open(encoding="ascii", newline="") as source:
        board = []
        for number, cells in enumerate(csv.reader(source, strict=True), 1):
            if len(cells) != SIZE or any(not cell.strip().isdecimal() for cell in cells):
                raise ValueError(f"Expected 13 decimal integers in CSV row {number}")
            board.append(list(map(int, cells)))
    return board


def read_boards(path):
    page = path.read_text(encoding="utf-8")
    marker = '<script id="boards" type="application/json">'
    if page.count(marker) != 1:
        raise ValueError("Expected a single embedded boards script")
    data, end, _ = page.split(marker)[1].partition("</script>")
    if not end:
        raise ValueError("Unterminated boards script")
    boards = json.loads(data)
    if not isinstance(boards, list) or len(boards) != BOARD_COUNT:
        raise ValueError(f"Expected {BOARD_COUNT} boards")
    return boards


def powers(values):
    return tuple(sum(n**degree for n in values) for degree in range(1, 5))


TARGET = powers(DIAGONAL)


def verify(board, flags):
    if not isinstance(board, list) or len(board) != SIZE:
        raise ValueError("Expected a 13 by 13 board")
    if any(not isinstance(row, list) or len(row) != SIZE for row in board):
        raise ValueError("Expected a 13 by 13 board")
    main = tuple(row[i] for i, row in enumerate(board))
    if main != DIAGONAL:
        raise ValueError("Main diagonal must contain the original primes in increasing order")
    seen = set()
    for i, row in enumerate(board, 1):
        for j, n in enumerate(row, 1):
            if type(n) is not int:
                raise ValueError(f"Expected an integer at ({i}, {j})")
            if not FIRST <= n <= LAST:
                raise ValueError(f"Outside the endpoints at ({i}, {j}): {n}")
            if not flags[n - FIRST]:
                raise ValueError(f"Composite at ({i}, {j}): {n}")
            if n in seen:
                raise ValueError(f"Repeated prime at ({i}, {j}): {n}")
            seen.add(n)

    lines = {f"Row {i}": row for i, row in enumerate(board, 1)}
    lines["Main diagonal"] = main
    lines["Other diagonal"] = tuple(row[-1 - i] for i, row in enumerate(board))
    fourths = set()
    for name, line in lines.items():
        totals = powers(line)
        if totals[:3] != TARGET[:3]:
            raise ValueError(f"{name} fails the first three power sums: {totals[:3]}")
        if totals[3] in fourths:
            raise ValueError(f"Repeated fourth-power sum on {name}")
        fourths.add(totals[3])
    for j, column in enumerate(zip(*board), 1):
        if sum(column) != TARGET[0]:
            raise ValueError(f"Column {j} fails the first power sum")
    return lines


def symmetric_pairs(line):
    """Count opposite offsets anywhere in the line and check their square contribution."""
    offsets = {n - CENTER for n in line}
    positive = {d for d in offsets if d > 0 and -d in offsets}
    singles = [d for d in offsets if -d not in offsets]
    squares = 2 * sum(d * d for d in positive)
    if squares + sum(d * d for d in singles) != 182 * STEP**2:
        raise ValueError("Incorrect centered square decomposition")
    if sum(singles) or sum(d**3 for d in singles):
        raise ValueError("Unpaired offsets fail the centered odd moments")
    return len(positive), squares


def controls(board, flags):
    """Make one change at a time. The last swap preserves every row and both diagonals."""
    def reject(example, reason):
        try:
            verify(example, flags)
        except ValueError as error:
            if str(error).startswith(reason):
                return
            raise
        raise ValueError(f"Accepted a damaged board: {reason}")

    for wrong, reason in (
        (FIRST - 2, "Outside the endpoints"),
        (FIRST + 1, "Composite"),
        (board[0][2], "Repeated prime"),
    ):
        changed = [row.copy() for row in board]
        changed[0][1] = wrong
        reject(changed, reason)
    for a, b, reason in (
        ((0, 0), (1, 1), "Main diagonal"),
        ((0, 1), (1, 2), "Row 1 fails"),
        ((0, 1), (0, 12), "Other diagonal fails"),
        ((0, 1), (0, 2), "Column 2 fails"),
    ):
        changed = [row.copy() for row in board]
        i, j = a
        k, l = b
        changed[i][j], changed[k][l] = changed[k][l], changed[i][j]
        reject(changed, reason)


def report(board, lines, flags):
    print("Primes in interval, distinct cells, center", sum(flags), SIZE**2, board[6][6])
    print("Common sums through cubes", *TARGET[:3])
    print("Main fourth-power sum", TARGET[3])
    print("Line | fourth sum minus main | opposite pairs | paired squared offsets | contains center")
    for name, line in lines.items():
        count, squares = symmetric_pairs(line)
        print(name, powers(line)[3] - TARGET[3], count, squares, CENTER in line, sep=" | ")
    columns = [powers(column) for column in zip(*board)]
    for degree, target in enumerate(TARGET, 1):
        matches = [j for j, sums in enumerate(columns, 1) if sums[degree - 1] == target]
        print("Power, columns matching the diagonal", degree, matches)
    print("Columns matching all three", [j for j, sums in enumerate(columns, 1) if sums[:3] == TARGET[:3]])
    print("Verified 15 distinct fourth sums and rejected seven damaged boards")


def subsets(entries):
    """One record per nonempty proper subset, including its cardinality."""
    totals = [(0, 0, 0, 0)]
    for p in sorted(entries):
        x = p - CENTER
        square = x*x
        cube = square*x
        totals += [(k+1, a+x, b+square, c+cube) for k, a, b, c in totals]
    if len(totals) != 4096:
        raise ValueError("Each comparison must replace twelve primes")
    return totals[1:-1]


def exchanges(lines, boards):
    original = frozenset(DIAGONAL)
    eighth = frozenset(boards[0][7])
    centers = {frozenset(board[6]): i for i, board in enumerate(boards, 1)}
    cached = {}
    divisible = [0, 0, 0]
    square_splits = []
    splits = [0, 0, 0]
    for line in lines - {original}:
        if len(original & line) != 1:
            raise ValueError("Expected one common prime")
        removed = original - line
        if removed not in cached:
            old = subsets(removed)
            cached[removed] = [Counter(row[:d+1] for row in old) for d in (1, 2, 3)]
        inserted = subsets(line - original)
        matches = []
        for d, counts in enumerate(cached[removed], 1):
            total = sum(counts[row[:d+1]] for row in inserted)
            if total % 2:
                raise ValueError("A matching exchange is missing its complement")
            matches.append(total // 2)
            divisible[d-1] += int(total > 0)
            splits[d-1] += total // 2
        if line == eighth:
            print("Row 8 decompositions up to complementation through each power", matches)
        if matches[1]:
            square_splits.append((centers.get(line, 0), matches[1]))
    print("Alternatives admitting smaller exchanges through each power", divisible)
    print("Unordered splits and middle rows splitting through squares", splits, sorted(square_splits))
    if divisible != [191, 4, 0] or splits != [196431, 14, 0]:
        raise ValueError("Unexpected count of smaller exchanges")


def verify_collection(boards, flags):
    fixed = [set(row) for row in boards[0]]
    other = tuple(row[-1 - i] for i, row in enumerate(boards[0]))
    middles = set()
    primes = set()
    line_sets = set()
    fourths = set()
    column_sets = set()
    matches = [0] * 4
    for number, board in enumerate(boards, 1):
        try:
            lines = verify(board, flags)
        except ValueError as error:
            raise ValueError(f"Board {number}: {error}") from error
        if lines["Other diagonal"] != other:
            raise ValueError(f"Board {number} changes the other diagonal")
        for i, row in enumerate(board):
            if i != 6 and set(row) != fixed[i]:
                raise ValueError(f"Board {number} changes row {i + 1} membership")
            primes.update(row)
        middle = frozenset(board[6])
        if middle in middles or symmetric_pairs(middle)[0] != 6:
            raise ValueError(f"Board {number} needs a new middle row with six opposite pairs")
        middles.add(middle)
        for line in lines.values():
            line_sets.add(frozenset(line))
            fourths.add(powers(line)[3])
        for column in zip(*board):
            column_sets.add(frozenset(column))
            for i, total in enumerate(powers(column)):
                matches[i] += total == TARGET[i]
    if len(line_sets) != BOARD_COUNT + 14 or len(fourths) != len(line_sets):
        raise ValueError("The distinct row and diagonal sets must have different fourth sums")
    print("Boards, distinct middle rows, union of primes", len(boards), len(middles), len(primes))
    print("Distinct row and diagonal sets, distinct fourth sums", len(line_sets), len(fourths))
    print("Distinct column sets, column matches by power", len(column_sets), matches)
    exchanges(line_sets, boards)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", nargs="?", type=Path, help="headerless CSV of the first board")
    parser.add_argument("--boards", type=Path, help="HTML containing all 178 boards")
    args = parser.parse_args()
    if not args.csv and not args.boards:
        parser.error("supply a CSV, --boards HTML, or both")
    boards = read_boards(args.boards) if args.boards else []
    board = read_board(args.csv) if args.csv else boards[0]
    flags = sieve()
    lines = verify(board, flags)
    controls(board, flags)
    report(board, lines, flags)
    if boards:
        if board != boards[0]:
            raise ValueError("The CSV differs from the first embedded board")
        verify_collection(boards, flags)
