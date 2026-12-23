"""Show which nine positions on each repeating path make equal line sums."""
from pathlib import Path

from prime_thirteen_figure import DARK, GOLD, INK, MUTED, TEAL, Rectangle, plt
from prime_thirteen_junction_plot import BASE, PINK, RULE, label
from prime_thirteen_magic import FIRST, ROWS, STEP, divisor, magic, verify


def panel(fig, left, first, step, pattern, middle, title):
    radius = max(pattern)
    center = first+(middle-1)*step
    square = magic(center, step+pattern[middle % 3], 3*step)
    selected = [first+r*step+pattern[r % 3] for r in ROWS]
    assert verify(square) == set(selected[middle-5:middle+4])
    label(fig, left, .835, title, 20, weight="bold")
    label(fig, left, .805, f"First prime  {first:,}     ·     Row step  {step:,}", 13.5, MUTED)
    ax = fig.add_axes([left, .318, .417, .465])
    ax.set(xlim=(-1.3, 6.9), ylim=(12.7, -1.65))
    ax.axis("off")
    offsets = (-radius, 0, radius)
    for x, heading in zip((-1, 0, 1, 2, 3), ("Row", f"−{radius}", "0", f"+{radius}", "Path value"), strict=True):
        ax.text(x, -1, heading, color=MUTED, size=12, ha="left" if x==3 else "center", va="center")
    for r in ROWS:
        for j, dx in enumerate(offsets):
            n = first+r*step+dx
            prime = divisor(n) is None
            ax.add_patch(Rectangle((j-.41, r-.403), .82, .806, color=BASE, lw=0))
            if prime:
                ax.plot(j, r, "o", markersize=6, color=MUTED)
    track = [offsets.index(pattern[r % 3]) for r in ROWS]
    ax.plot(track, ROWS, color="#48758a", lw=1.7, zorder=3)
    for r, n in enumerate(selected):
        p = divisor(n)
        color = PINK if p else GOLD if n==center else TEAL
        ax.plot(track[r], r, "s", markersize=15, color=color, zorder=4)
        if p:
            ax.text(track[r], r, "×", size=13, ha="center", va="center", color=DARK,
                    weight="bold", zorder=5)
            ax.text(5.55, r, f"÷ {p}", va="center", size=13.5, color=PINK)
        ax.text(-1, r, str(r+1), size=12.5, ha="center", va="center",
                color=GOLD if n==center else MUTED)
        ax.text(3, r, f"{n:,}", size=14.5, va="center", family="monospace", color=color)
    label(fig, left, .272, f"Rows {middle-4}–{middle+4} rearranged", 17, weight="bold")
    label(fig, left, .245, f"Each row, column and diagonal sums to {3*center:,}.", 13.1, MUTED)
    grid = fig.add_axes([left, .067, .423, .158])
    grid.set(xlim=(0, 3), ylim=(3, 0))
    grid.axis("off")
    for r, row in enumerate(square):
        for col, n in enumerate(row):
            source = selected.index(n)+1
            grid.add_patch(Rectangle((col, r), .966, .931,
                                     color="#43382b" if n==center else BASE, lw=0))
            grid.text(col+.483, r+.285, f"Row {source}", ha="center", va="center",
                      size=10.8, color=GOLD if n==center else MUTED)
            grid.text(col+.483, r+.642, f"{n:,}", size=14, ha="center", va="center",
                      family="monospace", weight="bold", color=GOLD if n==center else INK)


def main():
    fig = plt.figure(figsize=(15.7, 15.4), facecolor=DARK)
    label(fig, .049, .936, "Two repeating paths through 13-prime lines", 29, weight="bold")
    label(fig, .049, .891, "Follow the squares down each grid. The three column offsets repeat every three rows.", 16, MUTED)
    panel(fig, .05, FIRST, STEP, (-444, 0, 444), 8, "Original line  ·  12 of 13 prime")
    panel(fig, .538, 118_091_917, 34_864_830, (0, -180, 180), 7, "Complete path  ·  13 of 13 prime")
    fig.add_artist(plt.Line2D([.5, .5], [.073, .852], lw=.9, color=RULE))
    for x, mark, name, color in [(.05, "s", "Path prime", TEAL), (.253, "s", "Magic square center", GOLD),
                                  (.538, "s", "Composite on path", PINK), (.78, "o", "Other prime", MUTED)]:
        fig.add_artist(plt.Line2D([x], [.036], color=color, marker=mark, markersize=10, linestyle="none"))
        label(fig, x+.015, .036, name, 12.5, INK, va="center")
    fig.savefig(Path(__file__).with_suffix(".png"), dpi=200, facecolor=DARK)
    plt.close(fig)


if __name__ == "__main__":
    main()
