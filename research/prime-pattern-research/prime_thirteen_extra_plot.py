"""A nested optimal extension of the original twenty square comparisons."""
import csv
from pathlib import Path

from prime_thirteen_extra import (
    ALLOWED, BEST, CERTIFICATE, FIRST, GROUPS, LIMIT, NEXT, START, STEP,
    cell, failures, fmpz, members,
)
from prime_thirteen_figure import BASE, BLUE, DARK, GOLD, INK, MUTED, Circle, Rectangle, plt

TEAL = "#43dbc4"
MONO = "DejaVu Sans Mono"
ADDED = [(9, 12), (6, 4), (5, 8), (3, 10), (12, 9)]


def path():
    with CERTIFICATE.open() as stream:
        options = {int(row["tests_hex"], 16): int(row["first_rival"])
                   for row in csv.DictReader(stream) if row["scope"] == "extend"}
    masks = [BEST]
    for i, j in ADDED:
        masks.append(masks[-1] | (1 << cell(i-1, j-1)))
    starts = [options[m] for m in masks]
    assert starts[:2] == [FIRST, NEXT] and starts[-1] == LIMIT
    assert all(failures(a) & (m ^ n) for a, m, n in zip(starts[:-1], masks[:-1], masks[1:]))
    assert not failures(LIMIT) & ALLOWED
    return starts


def matrix(fig):
    ax = fig.add_axes([.033, .248, .431, .58])
    ax.set(xlim=(-1.6, 12.65), ylim=(12.65, -1.6), aspect="equal")
    ax.axis("off")
    chosen = {GROUPS[k][0] for k in members(BEST)}
    numbers = {(i-1, j-1): n for n, (i, j) in enumerate(ADDED, 1)}
    allowed = {pair for k in members(ALLOWED) for pair in GROUPS[k]}
    assert len(allowed - chosen - numbers.keys()) == 22
    for i in range(13):
        ax.text(i, -1.05, str(i+1), color=MUTED, ha="center", va="center", size=12, family=MONO)
        ax.text(-1.05, i, str(i+1), color=MUTED, ha="center", va="center", size=12, family=MONO)
        for j in range(13):
            key = i, j
            fill = TEAL if key in chosen else GOLD if key in numbers else "#192c44"
            ax.add_patch(Rectangle((j-.447, i-.447), .894, .894, fc=fill, lw=0))
            if key in numbers:
                ax.text(j, i, str(numbers[key]), color=DARK, ha="center", va="center",
                        size=14, weight="bold")
            elif key in allowed and key not in chosen:
                ax.add_patch(Circle((j, i), .145, fc=BLUE, lw=0))
            elif i == j:
                ax.plot([j-.18, j+.18], [i+.18, i-.18], color="#587087", lw=1.4)
    for x, color, text, marker in [(.068, TEAL, "Original 20", "s"), (.185, GOLD, "Next five", "s"),
                                   (.289, BLUE, "Other allowed cells", "o")]:
        fig.add_artist(plt.Line2D([x], [.214], marker=marker, color=color, markersize=9,
                                  transform=fig.transFigure))
        fig.text(x+.012, .214, text, color=MUTED, size=12, va="center")


def ranges(fig, starts):
    for x, t, align in ((.493, "Clues", "left"), (.575, "Cell added", "left"),
                        (.951, "First different start", "right")):
        fig.text(x, .78, t, color=MUTED, size=13, ha=align)
    for k, start in enumerate(starts):
        y = .718-.084*k
        fig.text(.496, y, str(20+k), color=INK, size=16, family=MONO)
        if k:
            i, j = ADDED[k-1]
            fig.text(.575, y, f"{k}   ({i}, {j})", color=GOLD, size=14, family=MONO)
        else:
            fig.text(.575, y, "Starting list", color=MUTED, size=14)
        fig.text(.951, y, f"{start:,}", color=INK, size=16, ha="right", family=MONO)
        for value, color in ((LIMIT, BASE), (start, TEAL)):
            fig.add_artist(Rectangle((.493, y-.024), .458*value/LIMIT, .009,
                                     transform=fig.transFigure, fc=color, lw=0))
    fig.text(.493, .207, "All 47 allowed cells pass at the final start.", color=BLUE, size=14)


def positions(fig):
    fig.add_artist(plt.Line2D([.055, .951], [.168, .168], color=BASE, lw=1.2,
                              transform=fig.transFigure))
    fig.text(.055, .119, "The first repeat at 21 clues", size=15, color=INK, weight="bold")
    fig.text(.055, .07, "Rows 6 and 13 are composite. The other eleven are prime.",
             size=13, color=MUTED)
    bad = []
    for i in range(13):
        x = .504+.036*i
        prime = bool(fmpz(NEXT+i*STEP).is_prime())
        if not prime:
            bad.append(i+1)
        fig.add_artist(Rectangle((x-.014, .07), .028, .048, fc=TEAL if prime else GOLD,
                                 transform=fig.transFigure, lw=0))
        fig.text(x, .094, str(i+1), size=13, weight="bold", color=DARK, ha="center", va="center")
    assert bad == [6, 13]


def main():
    fig = plt.figure(figsize=(16, 10), facecolor=DARK)
    fig.text(.054, .925, "Five more clues identify the 13-prime line past four billion",
             size=26, weight="bold", color=INK)
    fig.text(.055, .876, f"The line starts at {START:,} and steps by {STEP:,}. Each colored cell asks "
             "whether the column value has a square root modulo the row value.", size=13.2, color=MUTED)
    fig.text(.493, .819, "Keeping the first 20 clues", color=INK, size=19, weight="bold")
    matrix(fig)
    ranges(fig, path())
    positions(fig)
    fig.savefig(Path(__file__).with_suffix(".png"), dpi=250, facecolor=DARK)
    plt.close(fig)


if __name__ == "__main__":
    main()
