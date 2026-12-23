"""Render the verified overlap leaders with and without the line in the score."""
from pathlib import Path

from prime_thirteen_junction_plot import (
    BASE, BLUE, DARK, GOLD, INK, LILAC, MUTED, PINK, RULE, TEAL, label, pixel, plt,
)
from prime_thirteen_overlay import (
    CENTER, FIRST, LEADERS, NEIGHBORS, SAVED, SIDE, STEP, pixels, trial,
)


def grid(fig, left, a, k, *, hidden=False):
    true = sum(1 << i for i, n in enumerate(pixels(a, k)) if trial(n))
    target = SIDE if hidden else SAVED
    assert (true & target).bit_count() == (20 if hidden else 27)
    count = (true & CENTER).bit_count()
    if hidden:
        assert count == 0
    label(fig, left, .778, f"Row step {STEP*k:,}", 17, weight="bold")
    caption = f"Top left {a:,}   ·   {true.bit_count()} primes"
    label(fig, left, .744, caption, 12.8, MUTED)
    ax = fig.add_axes([left-.008, .297, .298, .423])
    ax.set(xlim=(-1.6, 12.65), ylim=(12.65, -1.6), aspect="equal")
    ax.axis("off")
    for i in range(13):
        ax.text(i, -1.06, str(i-6), ha="center", va="center", size=10.6,
                color=LILAC if i == 6 else MUTED)
        ax.text(-1.08, i, str(i+1), ha="center", va="center", size=10.6,
                color=GOLD if not hidden and i == 11 else MUTED)
    for i in range(169):
        row, col = divmod(i, 13)
        here, original = true >> i & 1, target >> i & 1
        if hidden and col == 6:
            pixel(ax, col, row, "#383357", "×", LILAC)
        elif not hidden and (row, col) in ((11, 6), (5, 4)):
            pixel(ax, col, row, GOLD, "+" if here else "×")
        elif here:
            pixel(ax, col, row, TEAL if original else BLUE, None if original else "+")
        elif original:
            pixel(ax, col, row, "#4f2948", "×", PINK)
        else:
            pixel(ax, col, row, BASE)
    if hidden:
        divisor = 11 if k == 986 else 1729
        assert (a+6) % divisor == (k*STEP) % divisor == 0
        text = f"Every center term is divisible by {divisor:,}"
    else:
        text = f"{count} in the middle  +  {27-count} on the sides  =  27"
    label(fig, left, .259, text, 13.3, LILAC if hidden else TEAL, weight="bold")


def legend(fig, hidden):
    for x, text, color in ((.039, "■  Matching prime", TEAL), (.235, "×  Missing prime", PINK),
                           (.429, "+  Extra prime", BLUE)):
        label(fig, x, .842, text, 13.9, color, weight="bold")
    if hidden:
        label(fig, .605, .842, "×  Center excluded from the score", 13.9, LILAC, weight="bold")
    else:
        label(fig, .605, .842, "■  Same change in all three squares", 13.9, GOLD, weight="bold")
    fig.add_artist(plt.Line2D([.039, .963], [.225, .225], color=RULE, lw=1))


def main():
    fig = plt.figure(figsize=(16.5, 11), facecolor=DARK)
    label(fig, .039, .927, "Three squares match 27 of the original 35 prime positions", 26, weight="bold")
    label(fig, .039, .884, "The closest matches across 399,602,830,237 placements. Column 0 holds the original line of 13. Each step to the right adds one.",
          14.4, MUTED)
    legend(fig, False)
    for x, (a, k) in zip((.039, .356, .673), LEADERS, strict=True):
        grid(fig, x, a, k)
    label(fig, .039, .174, "Only the twelfth prime is missing from all three", 18, GOLD, weight="bold")
    label(fig, .039, .133, "At row 12, column 0, the original has 15,263,953. The corresponding numbers above have least divisors 37, 67 and 19, from left to right.",
          13.6, INK)
    label(fig, .039, .092, "At row 6, column −2, the reverse happens. All three have a prime where the original has 15,083,771, a multiple of 73.",
          13.6, INK)
    label(fig, .039, .039, "Each square stays within 1 to 536,838,145. The 1,489 row steps are multiples of 30,030. Rows and columns keep their original orientation.",
          12.6, MUTED)
    fig.savefig(Path(__file__).with_name("prime_thirteen_overlay.png"), dpi=220)
    plt.close(fig)

    fig = plt.figure(figsize=(16.5, 11), facecolor=DARK)
    label(fig, .039, .927, "The two closest side patterns have empty centers", 26, weight="bold")
    label(fig, .039, .884, "Hide the line of 13 and score the other 22 primes. These two squares match 20 of them. Only the original matches more.",
          14.6, MUTED)
    legend(fig, True)
    for x, (a, k) in zip((.039, .356), NEIGHBORS, strict=True):
        grid(fig, x, a, k, hidden=True)
    label(fig, .673, .778, "635 other placements", 17, weight="bold")
    label(fig, .673, .744, "At least 18 of 22 side primes match", 12.8, MUTED)
    label(fig, .673, .676, "508", 35, LILAC, weight="bold")
    label(fig, .673, .638, "have zero primes in column 0", 14, INK)
    label(fig, .673, .594, "A single divisor explains 506 of them.", 13.4, MUTED)
    for i, (score, empty, total) in enumerate(((20, 2, 2), (19, 37, 48), (18, 469, 585))):
        y = .501-i*.101
        label(fig, .673, y, f"{score} matches", 13.5, INK)
        label(fig, .957, y, f"{empty} of {total} empty", 13, LILAC, ha="right")
        for size, color in ((1, RULE), (empty/total, LILAC)):
            fig.add_artist(plt.Rectangle((.673, y-.031), .284*size, .013,
                                         transform=fig.transFigure, color=color, lw=0))
    label(fig, .039, .174, "Why the center disappears", 18, weight="bold")
    label(fig, .039, .133, "Both the first center number and every row step share a divisor. On the left it is 11. In the second square it is 1,729 = 7 × 13 × 19.",
          13.9, INK)
    label(fig, .039, .092, "Just keeping the four side columns clear of primes through 13 leaves 378 possible starting remainders. Of these, 282 already block the center.",
          13.4, INK)
    label(fig, .039, .039, "The scan covered 399,602,830,237 placements at every multiple of 30,030 that fits inside 1 to 536,838,145.",
          12.6, MUTED)
    fig.savefig(Path(__file__).with_name("prime_thirteen_overlay_hidden.png"), dpi=220)
    plt.close(fig)


if __name__ == "__main__":
    main()
