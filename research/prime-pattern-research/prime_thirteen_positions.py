"""Plot the two diagonals, four-prime L and ten shared marks with the first repeat."""

from pathlib import Path

from matplotlib.lines import Line2D
from prime_thirteen_directions import FIRST, STEP, CORNERS, L_SHAPE, ROWS, COLUMNS
from prime_thirteen_figure import BLUE, DARK, GOLD, INK, MUTED, TEAL, Rectangle, plt
from prime_thirteen_holdout_check import prime
from prime_thirteen_identify import REPEAT, SIGNATURE

CORAL = "#ff9284"
EMPTY = "#1d3047"


def sites(a):
    return {(r, x) for r in ROWS for x in COLUMNS if prime(a+r*STEP+x)}


def draw(fig, left, data, highlight, geometry=False, blocked=False):
    panel = fig.add_axes([left, .218, .286, .522])
    panel.set(xlim=(-7.8, 6.6), ylim=(12.65, -1.72), aspect="equal")
    panel.axis("off")
    for x in COLUMNS:
        panel.text(x, -1.02, f"{x:+d}" if x else "0", color=MUTED,
                   size=10.7, family="monospace", ha="center", va="center")
    for r in ROWS:
        panel.text(-7.23, r, str(r+1), size=10.7, family="monospace",
                   color=MUTED, ha="center", va="center")
        for x in COLUMNS:
            cell = r, x
            fill = EMPTY
            if cell in data:
                fill = TEAL if x == 0 else BLUE
            if cell in highlight:
                fill = GOLD
            if geometry and cell in L_SHAPE:
                fill = CORAL
            if blocked and x == 0:
                assert cell not in data and (REPEAT+r*STEP) % 5 == 0
                fill = "#422739"
                panel.text(x, r, "×", color=CORAL, ha="center", va="center", size=16)
            panel.add_patch(Rectangle((x-.456, r-.456), .912, .912, color=fill, lw=0))
    if geometry:
        for sign in (-1, 1):
            panel.plot([-6*sign, 6*sign], [0, 12], lw=1.65, color=GOLD, alpha=.94)
        for r, x in CORNERS | {(6, 0)}:
            panel.plot(x, r, marker="o", ms=6, color=DARK)


def main():
    original = sites(FIRST)
    repeat = sites(REPEAT)
    assert len(original) == 35 and len(repeat) == 20
    assert original & repeat == SIGNATURE | {(6, 4)}
    assert L_SHAPE <= original & repeat
    fig = plt.figure(figsize=(17.2, 9.4), facecolor=DARK)

    def label(x, y, text, size, color=INK, weight="normal"):
        fig.text(x, y, text, size=size, color=color, weight=weight)

    label(.041, .919, "Ten neighboring primes locate the 13-prime line", 29, weight="bold")
    label(.041, .866, "Each row adds 30,030. Each column adds 1. The center column is at offset 0.", 15, MUTED)
    columns = [
        ("Two diagonal triples", "Center prime  15,113,803", original, CORNERS | {(6, 0)},
         "Four corners and the center are prime.", "The coral L rules out a run of 16."),
        ("The original square", "First center  14,933,623", original, SIGNATURE,
         "One match in 536,477,773 placements.", "Every nine-mark subset repeats."),
        ("First repeat beyond the grid", "First center  554,155,705", repeat, SIGNATURE,
         "All ten gold positions repeat here.", "Every center value is divisible by 5."),
    ]
    for i, (title, subtitle, data, highlight, note, detail) in enumerate(columns):
        left = .041 + .319*i
        label(left, .785, title, 18.5, weight="bold")
        label(left, .747, subtitle, 12.8, MUTED)
        draw(fig, left-.008, data, highlight, geometry=i == 0, blocked=i == 2)
        label(left, .161, note, 12.5)
        label(left, .124, detail, 12.5, MUTED)
    handles = [Line2D([], [], color=color, marker="s", ms=10, ls="none", label=name)
               for color, name in [(GOLD, "Highlighted primes"), (TEAL, "Center prime"),
                                   (BLUE, "Other prime"), (CORAL, "Four-prime L"),
                                   (EMPTY, "Composite")]]
    handles.append(Line2D([], [], color=CORAL, marker="x", ms=10, mew=2, ls="none",
                          label="Multiple of 5 in the center"))
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(.03, .027), ncol=6,
               frameon=False, labelcolor=INK, fontsize=12.5, handletextpad=.4)
    fig.savefig(Path(__file__).with_suffix(".png"), dpi=220, facecolor=DARK)
    plt.close(fig)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    main()
