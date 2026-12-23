"""Illustrate the four outer marks and the highest half-turn scores."""

from pathlib import Path

from prime_thirteen_ends import EXTRAS, ROWS, FIRST, STEP, residue_set, side_marks
from prime_thirteen_figure import BLUE, DARK, GOLD, INK, MUTED, TEAL, Rectangle, plt
from prime_thirteen_rotation import AXIS, ORIGINAL, marks, matches

CORAL = "#ff9788"
DIM = "#647e9c"
SLATE = "#213652"
EMPTY = "#192a42"
LABELS = dict(zip(EXTRAS, "ABCD", strict=True))


def label(fig, x, y, text, size=14, color=INK, **style):
    fig.text(x, y, text, size=size, color=color, **style)


def squares(ax, x, y, color, letter=None, width=.904):
    ax.add_patch(Rectangle((x-width/2, y-width/2), width, width, lw=0, color=color))
    if letter is not None:
        ax.text(x, y, letter, ha="center", va="center", size=11, weight="bold", color=DARK)


def residue_bar(fig, y, p, side, forced, note):
    known = residue_set(side, p)
    new = {(r+2*x) % p: name for (r,x), name in LABELS.items() if (r+2*x) % p not in known}
    assert set(range(p)) - known - new.keys() == {forced}
    label(fig, .043, y+.017, f"Mod {p}", 15, weight="bold")
    ax = fig.add_axes([.119, y, .609, .053])
    ax.set(xlim=(-.5, 28.5), ylim=(-.5, .5))
    ax.axis("off")
    for j in range(p):
        fill = CORAL if j == forced else GOLD if j in new else TEAL if j < 13 else BLUE
        ax.add_patch(Rectangle((j-.465, -.45), .93, .90, color=fill, lw=0))
        ax.text(j, 0, str(j), ha="center", va="center", color=DARK, weight="bold", size=11)
        if j in new:
            ax.text(j, .66, new[j], ha="center", color=GOLD, weight="bold", size=10, clip_on=False)
    label(fig, .75, y+.018, note, 13.4, CORAL, weight="bold")


def plot_ends():
    side = set(side_marks(FIRST, STEP, range(-24, 25)))
    old = {(r,x) for r,x in side if abs(x) <= 6}
    assert len(old) == 22 and len(side) == 45 and LABELS.keys() <= side
    fig = plt.figure(figsize=(17, 10.7), facecolor=DARK)
    label(fig, .042, .929, "Four more primes fix the length of the line at 13", 28, weight="bold")
    label(fig, .043, .883, "Each row adds 30,030. Move one column right to add 1. The outline shows the original 35 primes.", 15, MUTED)
    ax = fig.add_axes([.039, .428, .923, .428])
    ax.set(xlim=(-26.3, 24.65), ylim=(12.66, -1.76), aspect="equal")
    ax.axis("off")
    for x in range(-24, 25):
        if x % 2 == 0:
            hue = GOLD if x in (-20,-14,24) else TEAL if x == 0 else MUTED
            ax.text(x, -1.13, f"{x:+d}" if x else "0", size=10.2, family="monospace",
                    color=hue, ha="center", va="center")
        for r in ROWS:
            fill = SLATE if abs(x) <= 6 else EMPTY
            if x == 0:
                fill = TEAL
            elif (r,x) in side:
                fill = BLUE if (r,x) in old else DIM
            if (r,x) in LABELS:
                fill = GOLD
            squares(ax, x, r, fill, LABELS.get((r,x)))
    for r in ROWS:
        ax.text(-25.52, r, str(r+1), color=MUTED, size=11, ha="right", va="center")
    ax.add_patch(Rectangle((-6.51, -.51), 13.02, 13.02, fill=False, edgecolor=INK, lw=1.3))
    for i, ((r,x), letter) in enumerate(LABELS.items()):
        left = .043 + .234*i
        label(fig, left, .372, letter, 18, GOLD, weight="bold")
        label(fig, left+.022, .372, f"{FIRST + r*STEP + x:,}", 17.3, INK, weight="bold")
        label(fig, left+.022, .339, f"Row {r+1}    Column {x:+d}", 12.6, MUTED)
    label(fig, .043, .273, "Each prime rules out a row for a multiple of 29 or 19", 18, weight="bold")
    label(fig, .043, .235, "Count rows from 0 here. Add twice the column offset and take the remainder. Only the coral row remains.", 13.5, MUTED)
    residue_bar(fig, .146, 29, old, 28, "28 ≡ −1   ·   Before the line")
    residue_bar(fig, .058, 19, old, 13, "13   ·   After the line")
    label(fig, .043, .014, "Teal marks the line. Blue marks its original neighbors. Gold adds A–D. The other primes, shown in gray, are optional.", 11.8, MUTED)
    fig.savefig(Path(__file__).with_name("prime_thirteen_ends.png"), dpi=220, facecolor=DARK)
    plt.close(fig)


def plot_pairs():
    fig = plt.figure(figsize=(16.2, 8.55), facecolor=DARK)
    label(fig, .042, .913, "Nine pairs of primes face each other across 15,113,803", 25.4, weight="bold")
    label(fig, .043, .85, "Rotate each grid by 180°. The gold and teal squares land on primes. Only two centers scored higher at step 30,030.", 14.2, MUTED)
    for j, center in enumerate((ORIGINAL, 440_177, 2_980_183)):
        left = .043 + j*.318
        data = marks(center, STEP)
        vertical, edge = matches(data, STEP)
        assert (len(vertical), len(edge)) == [(6,3), (4,6), (5,5)][j]
        ax = fig.add_axes([left, .234, .279, .531])
        ax.set(xlim=(-6.56,6.56), ylim=(6.56,-6.56), aspect="equal")
        ax.axis("off")
        for r in AXIS:
            for x in AXIS:
                delta = r*STEP+x
                fill = EMPTY
                if delta in data:
                    fill = BLUE
                    if -delta in data:
                        fill = GOLD if x else TEAL
                squares(ax, x, r, fill)
        for k in edge:
            r = (k+6)//STEP
            x = k-r*STEP
            ax.plot([-x, x], [-r,r], color=GOLD, lw=1.4, alpha=.78)
        ax.plot(0, 0, marker="o", ms=8.6, color=DARK, markeredgecolor=INK, markeredgewidth=1.75)
        label(fig, left, .787, f"Center  {center:,}", 17.5, weight="bold")
        label(fig, left, .177, f"{len(vertical)+len(edge)} pairs   ·   {len(data)} primes", 15.5, weight="bold")
        label(fig, left, .131, f"{len(vertical)} vertical pairs and {len(edge)} across the edges", 13.0, MUTED)
    label(fig, .043, .049, "Each pair sums to twice its center. The blue primes have a composite opposite them. The middle prime pairs with itself and is excluded.", 13, MUTED)
    fig.savefig(Path(__file__).with_name("prime_thirteen_rotation.png"), dpi=220, facecolor=DARK)
    plt.close(fig)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    plot_ends()
    plot_pairs()
