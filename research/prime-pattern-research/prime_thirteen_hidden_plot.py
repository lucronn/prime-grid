"""Compare the nine prime clues in the original and first recurring pair of grids."""
from pathlib import Path

from prime_thirteen_hidden import A, B, GAP, INDEX, MATCHES, PIVOT, REPEAT, SIDE, TERMS, compare, is_prime
from prime_thirteen_junction_plot import BASE, BLUE, DARK, GOLD, INK, MUTED, PINK, RULE, TEAL, label, pixel, plt

AXIS = "#354157"


def overlay(fig, left, pivot, name):
    first, second = compare(pivot)
    shared = first & second & SIDE
    label(fig, left, .765, name, 17, weight="bold")
    label(fig, left, .723, f"Pivot {pivot:,}   ·   {len(shared)} matches away from the lines", 13.5, MUTED)
    ax = fig.add_axes([left, .276, .424, .425])
    ax.set(xlim=(-1.35, 12.6), ylim=(12.6, -1.5), aspect="equal")
    ax.axis("off")
    for x in TERMS:
        color = GOLD if x in (8, 12) else MUTED
        ax.text(x, -1.05, x+1, color=color, va="center", ha="center", size=10.5)
        ax.text(-1, x, x+1, color=MUTED, va="center", ha="center", size=10.5)
        for y in TERMS:
            pos = x, y
            if pos not in SIDE:
                pixel(ax, x, y, AXIS, "×", MUTED)
            elif (x-INDEX, y) in MATCHES:
                pixel(ax, x, y, PINK, "2")
            elif pos == (12, 5):
                assert pos in first
                pixel(ax, x, y, GOLD, "A")
            elif pos in shared:
                pixel(ax, x, y, BLUE, "2")
            else:
                pixel(ax, x, y, BASE)
    lines = fig.add_axes([left, .082, .424, .146])
    lines.set(xlim=(-5, 16.7), ylim=(2.9, -.8), aspect="equal")
    lines.axis("off")
    for row, (title, start, end, step) in enumerate((("Original", -7, 5, GAP),
                                                      ("Line A", 0, 13, A),
                                                      ("Line B", 0, 12, B))):
        lines.text(-5, row, title, color=INK, size=12.5, va="center", weight="bold")
        hits = 0
        for i in range(start, end+1):
            prime = is_prime(pivot+i*step)
            hits += prime
            pixel(lines, i-start, row, TEAL if prime else BASE)
        lines.text(16.7, row, f"{hits} / {end-start+1}", color=TEAL if hits else MUTED,
                   va="center", ha="right", size=12.5, weight="bold")


if __name__ == "__main__":
    fig = plt.figure(figsize=(15, 11), facecolor=DARK)
    label(fig, .052, .923, "The same nine prime clues, two different outcomes", 26, weight="bold")
    label(fig, .052, .876, "The four pink pixels each contain a prime in both grids. Gold adds one prime in grid A. Blue shows extra matches.",
          14, MUTED)
    label(fig, .052, .839, "The × marks hide the three lines. Their prime positions appear in green below each picture.", 14, MUTED)
    fig.add_artist(plt.Line2D([.5, .5], [.092, .775], color=RULE, lw=1))
    overlay(fig, .052, PIVOT, "Original placement")
    overlay(fig, .529, REPEAT, "First repeat beyond the grid")
    label(fig, .052, .044, "Across one column adds 30,030. Down one row adds 363,836,195,652,930 in A or 445,167,407,594,910 in B.",
          13.8, MUTED)
    fig.savefig(Path(__file__).with_name("prime_thirteen_hidden.png"), dpi=230)
    plt.close(fig)
