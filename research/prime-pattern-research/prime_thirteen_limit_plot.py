"""The first two rivals to the longest-lived single-column grid pattern."""

import csv
from pathlib import Path

from prime_thirteen_extra import GROUPS, START, STEP, YES, cell, failures, fmpz, members
from prime_thirteen_figure import BASE, BLUE, DARK, GOLD, INK, MUTED, TEAL, Circle, Rectangle, plt
from prime_thirteen_limit import CERTIFICATE, PATTERN, RECORD, SECOND

PINK = "#ff8988"
MONO = "DejaVu Sans Mono"


def main():
    with CERTIFICATE.open() as stream:
        mask = int(next(csv.DictReader(stream))["tests_hex"], 16)
    chosen = {GROUPS[k][0] for k in members(mask)}
    eligible = {p for k in members(PATTERN) for p in GROUPS[k]}
    pair = {(8, 3), (8, 9)}
    assert len(chosen) == 31 and chosen <= eligible and len(eligible) == 53
    assert not pair.intersection(YES) and not failures(RECORD) & PATTERN
    assert not failures(SECOND) & PATTERN

    fig = plt.figure(figsize=(16, 10), facecolor=DARK)
    fig.text(.047, .922, "The first repeat of all 31 clues has ten primes", color=INK,
             size=27, weight="bold")
    fig.text(.047, .875, "Each square test asks whether the column value has a square root "
             "modulo the row value. Each line advances by 30,030.", color=MUTED, size=14)
    ax = fig.add_axes([.032, .233, .936, .61])
    ax.set(xlim=(-1.58, 33.5), ylim=(12.72, -1.7))
    ax.axis("off")

    def label(x, y, text, color=MUTED, size=12, align="center", family=MONO):
        ax.text(x, y, text, color=color, fontsize=size, ha=align, va="center", family=family)

    columns = [(18.75, "13 primes", START), (25.8, "First repeat", RECORD),
               (33.15, "After product test", SECOND)]
    label(13.83, -1, "Row", INK, 13, "right", "DejaVu Sans")
    for x, title, _ in columns:
        label(x, -1, title, INK, 13, "right", "DejaVu Sans")
    for i in range(13):
        label(i, -1, str(i+1))
        label(-1, i, str(i+1))
        if i % 2 == 0:
            ax.add_patch(Rectangle((13.0, i-.48), 20.4, .96, fc="#122137", lw=0))
        if i == 8:
            ax.add_patch(Rectangle((13.0, i-.49), 20.4, .98, fc="#273044", lw=0))
        label(13.83, i, str(i+1), GOLD if i == 8 else MUTED, align="right")
        for x, _, a in columns:
            n = a+i*STEP
            prime = bool(fmpz(n).is_prime())
            color = INK if a == START else TEAL if prime else PINK
            label(x, i, f"{n:,}", color, 13.2, "right")
            if not prime:
                ax.plot(x-5.47, i, marker="x", color=PINK, ms=8, mew=2)
        for j in range(13):
            key = i, j
            fill = TEAL if key in chosen else BASE if key in eligible else "#13243a"
            ax.add_patch(Rectangle((j-.45, i-.45), .90, .90, fc=fill, lw=0))
            if key in eligible and key not in chosen:
                ax.add_patch(Circle((j, i), .145, fc=BLUE, lw=0))
            if key in pair:
                ax.add_patch(Rectangle((j-.42, i-.42), .84, .84, fc="none", ec=GOLD, lw=2))
                label(j, i, "×", GOLD, 16)
            if i == j:
                ax.plot([j-.18, j+.18], [i+.18, i-.18], color="#566981", lw=1.5)
    for x, marker, color, text in [(.052, "s", TEAL, "31 selected clues"),
                                   (.277, "o", BLUE, "22 other allowed cells"),
                                   (.553, "s", GOLD, "Multiply columns 4 and 10"),
                                   (.844, "x", PINK, "Composite")]:
        fig.add_artist(plt.Line2D([x], [.185], marker=marker, color=color, markersize=10,
                                 markerfacecolor="none" if color == GOLD else color,
                                 markeredgewidth=2, transform=fig.transFigure))
        fig.text(x+.016, .185, text, color=INK, size=13, va="center")
    fig.add_artist(plt.Line2D([.047, .952], [.147, .147], color=BASE, lw=1, transform=fig.transFigure))
    fig.text(.047, .094, "Row 9 passes all six original positive comparisons.", color=GOLD,
             size=16, weight="bold")
    fig.text(.047, .046, "The product of columns 4 and 10 has a square root on the original line. "
             "On the first repeat, the factor 31 rules out a root.", color=MUTED, size=13)
    fig.savefig(Path(__file__).with_suffix(".png"), dpi=250, facecolor=DARK)
    plt.close(fig)


if __name__ == "__main__":
    main()
