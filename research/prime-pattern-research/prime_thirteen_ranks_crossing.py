"""Verify the two hidden rows locally and plot the second intersection."""
from itertools import product
from pathlib import Path

from flint import fmpz
import numpy as np

from prime_thirteen_figure import BASE, BLUE, DARK, GOLD, INK, MUTED, TEAL, Rectangle, plt
from prime_thirteen_ranks import fit, forcing_subsets, ranks
from prime_thirteen_ranks_disjoint import GAP, START, OFFSETS

OTHER = 232_420_049
CHANGED = (3, 5)
MONO = "DejaVu Sans Mono"


def verify(start):
    targets = start+OFFSETS
    values = targets.copy()
    if start == OTHER:
        values[list(CHANGED)] += 38
        assert [i for i, n in enumerate(targets) if not fmpz(int(n)).is_prime()] == list(CHANGED)
    local = np.array([p for p in range(start-2000, start+12*GAP+2001, 2) if fmpz(p).is_prime()])
    positions = ranks(local, values)
    radius, rank, unique = fit(values, positions)
    bound, value, other_unique = fit(values, positions, local)
    assert unique and other_unique and rank[6] == value[6] == positions[6]
    steps = rank[1]-rank[0], value[1]-value[0]
    assert steps == ((1815, 1814) if start == START else (1557, 1558))
    twin_shift = -2 if start == START else 2
    assert fmpz(int(values[6])+twin_shift).is_prime()
    if start == OTHER:
        # Removing an intervening prime subtracts one from every later rank.
        # Determine whether the rank fit alone can move to the larger twin.
        for i in range(12):
            after = tuple(pos-int(j > i) for j, pos in enumerate(positions))
            error, new, only = fit(values, after)
            assert error == 39 and only == (i < 9)
            if only:
                assert new[6]-after[6] == -int(i >= 6)
        assert local[positions[6]-2] == 232_600_187
        print("Deletion regions", np.diff(np.array(positions)[[0, 6, 9, 12]])-[6, 3, 3])
        for shift in (38, -198, 198):
            hits = [i for i, t in enumerate(targets, 1) if fmpz(int(t)+shift).is_prime()]
            print("Column", shift, "prime rows", hits)
    rank_rows = forcing_subsets(values, positions, radius, None)
    value_rows = forcing_subsets(values, positions, bound, local)
    print(start, "rows", rank_rows, value_rows)
    assert rank_rows == ([(9, 10, 13)] if start == START else [(3, 10, 13)])
    assert value_rows == ([(9, 10, 13)] if start == START else [(2, 10, 13)])
    options = []
    for i in CHANGED:
        a, b = rank[i]-1, value[i]-1
        indices = range(a-radius, a+radius+1)
        allowed = {int(local[j]-targets[i]) for j in indices if abs(local[j]-local[b]) <= bound}
        assert allowed == {int(p-targets[i]) for j, p in enumerate(local)
                           if abs(p-local[b]) <= bound and abs(a-j) <= radius}
        options.append(allowed)
    left, right = options
    same = left & right
    opposed = left & {-x for x in right}
    both = sorted(x for x in same if x > 0 and -x in same)
    print("Options", len(left), len(right), "same", sorted(same), "opposed", sorted(opposed),
          "rectangles", both)
    assert both == ([] if start == START else [198])
    for x, y in product(left, right):
        adjusted = values.copy()
        adjusted[list(CHANGED)] = targets[list(CHANGED)]+[x, y]
        actual = ranks(local, adjusted)
        assert max(abs(i-j) for i, j in zip(actual, rank, strict=True)) == radius
        assert max(abs(adjusted-local[np.array(value)-1])) == bound
    return targets, values


def draw(targets, values):
    fig = plt.figure(figsize=(16, 10), facecolor=DARK)
    fig.text(.047, .925, "Two moves reveal a second crossing", color=INK, size=30, weight="bold")
    fig.text(.048, .872, "Start at 232,420,049 and add 30,030 per row. Moving rows 4 and 6 right by 38 gives thirteen primes.",
             color=MUTED, size=16)
    grid = fig.add_axes([.048, .205, .62, .595])
    grid.axis("off")
    grid.set(xlim=(-44, 41), ylim=(12.65, -1.65))
    grid.text(-44, -1.12, "Row", color=MUTED, size=12, va="center")
    for x in (-38, -28, -16, -10, -6, 0, 14, 24, 32, 38):
        grid.text(x, -1.12, f"{x:+}" if x else "0", ha="center", va="center", color=GOLD if x == 38 else MUTED,
                  size=12, family=MONO)
    for i, t in enumerate(targets):
        grid.text(-42.5, i, str(i+1), ha="center", va="center", color=INK, family=MONO, size=13)
        if i in CHANGED:
            grid.add_patch(Rectangle((-39, i-.46), 78, .92, fc="#313140", lw=0))
        for x in range(-38, 39, 2):
            n = int(t+x)
            grid.add_patch(Rectangle((x-.84, i-.34), 1.68, .68, fc=BASE, lw=0))
            if fmpz(n).is_prime():
                selected = n == values[i]
                color = GOLD if selected and x else (TEAL if selected else BLUE)
                grid.scatter(x, i, color=color, marker="s", s=115 if selected else 28, zorder=3)
            elif x == 0:
                grid.scatter(x, i, color=GOLD, marker="x", s=78, linewidth=2, zorder=4)
    grid.add_patch(Rectangle((-.99, -.49), 1.98, 12.98, ec=TEAL, fc="none", lw=1.1))
    grid.add_patch(Rectangle((37.02, 2.52), 1.96, 2.96, ec=GOLD, fc="none", lw=1.1))
    grid.text(-39, 13.15, "Horizontal shift in integers   ·   Each cell is an odd number", color=MUTED, size=13)

    table = fig.add_axes([.694, .205, .258, .595])
    table.set(xlim=(0, 1), ylim=grid.get_ylim())
    table.axis("off")
    table.text(.01, -1.12, "Chosen prime", color=MUTED, size=13, va="center")
    table.text(.98, -1.12, "Rank difference", color=MUTED, size=13, ha="right", va="center")
    for i, n in enumerate(values):
        color = GOLD if i in CHANGED else (TEAL if i == 6 else INK)
        table.text(.01, i, f"{n:,}", color=color, va="center", family=MONO, size=15, weight="bold" if i == 6 else "normal")
        table.text(.97, i, f"{6-i:+}" if i != 6 else "0", color=TEAL if i == 6 else INK,
                   ha="right", va="center", family=MONO, size=15)
    for x, color, symbol, label in [(.049, TEAL, "■", "Original prime"), (.206, GOLD, "■", "Moved prime"),
                                    (.365, BLUE, "■", "Other prime"), (.527, GOLD, "×", "Composite target")]:
        fig.text(x, .132, symbol, color=color, size=15)
        fig.text(x+.018, .133, label, color=INK, size=13)
    fig.text(.048, .078, "The best fits advance by 1,557 and 1,558 places in the prime list. Their rank difference falls by one per row.",
             color=MUTED, size=14)
    fig.text(.048, .038, "Both reach 232,600,229 on row 7. In the original column, the rank difference rises by one per row.",
             color=INK, size=14)
    fig.savefig(Path(__file__).with_suffix(".png"), dpi=240)
    plt.close(fig)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    verify(START)
    draw(*verify(OTHER))
