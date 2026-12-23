"""Draw the two matching lines and the five products that rule out earlier rivals."""
from csv import DictReader
from pathlib import Path

from prime_thirteen_figure import BASE, DARK, GOLD, INK, MUTED, TEAL, Rectangle, plt
from prime_thirteen_products import (
    CSV, FIVE, GROUPS, LAST, MAIN, ORIGINAL, ROWS, START, STEP, encode, members,
    negatives, radical, rejects,
)

MONO = "DejaVu Sans Mono"
COLORS = (GOLD, "#ff9fa7", "#caafff", "#a4d5ff", "#ebe989")


def main():
    cells = {(i, j) for k in members(MAIN) for i, j in GROUPS[k]}
    extra = {(i-1, j-1): k for k, (i, *columns) in enumerate(FIVE) for j in columns}
    assert len(cells) == 43 and len(extra) == 11 and not cells.intersection(extra)
    assert all(negatives(i, LAST+i*STEP) == ORIGINAL[i] for i in ROWS)
    with CSV.open() as stream:
        rivals = [int(r["start"]) for r in DictReader(stream) if r["passes_43"] == "1"]
    assert len(rivals) == 34 and rivals[-1] == LAST
    fig = plt.figure(figsize=(17.5, 11.5), facecolor=DARK)
    fig.text(.042, .924, "Two lines of 13 primes agree on all 156 square tests",
             color=INK, fontsize=28, weight="bold")
    fig.text(.043, .877, "Each line steps by 30,030. A cell asks whether the column number "
             "has a square root modulo the row number.", color=MUTED, fontsize=16)
    ax = fig.add_axes([.031, .263, .933, .578])
    ax.set(xlim=(-1.7, 33.9), ylim=(12.72, -1.67))
    ax.axis("off")

    def label(x, y, value, color=MUTED, size=13, align="center", family=MONO, weight="normal"):
        ax.text(x, y, value, color=color, fontsize=size, ha=align, va="center",
                family=family, weight=weight)

    for x, title in [(15.5, "Row"), (22.1, "Original primes"), (33.2, "First all-prime match")]:
        label(x, -1.04, title, INK, 15, "right", "DejaVu Sans", "bold")
    for i in ROWS:
        label(i, -1.04, str(i+1))
        label(-1, i, str(i+1))
        if i % 2 == 0:
            ax.add_patch(Rectangle((13.5, i-.49), 20.3, .98, fc="#122239", lw=0))
        label(15.5, i, str(i+1), align="right")
        for x, start in [(22.1, START), (33.2, LAST)]:
            label(x, i, f"{start+i*STEP:,}", INK if start == START else TEAL, 16, "right")
        for j in ROWS:
            key = (i, j)
            fill = TEAL if key in cells else "#15273d"
            ax.add_patch(Rectangle((j-.446, i-.446), .892, .892, fc=fill, lw=0))
            if key in extra:
                k = extra[key]
                ax.add_patch(Rectangle((j-.42, i-.42), .84, .84, fc=DARK, ec=COLORS[k], lw=1.7))
                label(j, i, str(k+1), COLORS[k], 14, weight="bold")
            elif i == j:
                ax.plot([j-.18, j+.18], [i+.18, i-.18], color="#637893", lw=1.6)
    fig.add_artist(Rectangle((.045, .222), .012, .018, fc=TEAL, transform=fig.transFigure))
    fig.text(.065, .231, "43 selected square tests", size=14, color=INK, va="center")
    fig.text(.36, .231, "For each numbered test, multiply the marked columns in its row.",
             size=14, color=MUTED, va="center")
    fig.add_artist(plt.Line2D([.043, .957], [.197, .197], color=BASE, lw=1.3,
                              transform=fig.transFigure))

    for k, test in enumerate(FIVE):
        row, *columns = test
        x = .045 + .185*k
        count = sum(rejects(a, *encode(test)) for a in rivals[:-1])
        fig.text(x, .151, f"{k+1}   Row {row}", color=COLORS[k], fontsize=15, weight="bold")
        fig.text(x, .111, " × ".join(f"C{j}" for j in columns), color=INK, fontsize=14, family=MONO)
        number = f"{radical(test):,}".replace("-", "−")
        fig.text(x, .076, f"Test for a root of {number}", color=INK, fontsize=12)
        fig.text(x, .041, f"Rejects {count} of 33 rivals", color=MUTED, fontsize=12)
    fig.savefig(Path(__file__).with_suffix(".png"), dpi=260, facecolor=DARK)
    plt.close(fig)


if __name__ == "__main__":
    main()
