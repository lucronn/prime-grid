"""Draw the replacement path and one six-prime substitution at two scales."""

from pathlib import Path

from prime_thirteen_figure import BASE, BLUE, DARK, GOLD, INK, MUTED, TEAL, plt
from prime_thirteen_moments import ALL_NEW, CENTER, STEP, line, offsets, prime, sums

RED = "#ff9e9f"
SECOND = (17_746_277, 6_726_720)


def note(fig, x, y, text, size=13, color=INK, weight="normal", **kwargs):
    fig.text(x, y, text, fontsize=size, color=color, weight=weight, va="center", **kwargs)


def path_panel(fig):
    note(fig, .044, .805, "A second path through all 13 rows", 18, TEAL, "bold")
    note(fig, .044, .761, "The two paths share only the middle prime.", 13.5, MUTED)
    xs = offsets(ALL_NEW)
    ys = range(1, 14)
    values = line(CENTER, STEP, ALL_NEW)
    assert all(map(prime, values))
    assert sums(values, 3) == sums(line(CENTER, STEP, (0,)*6), 3)
    ax = fig.add_axes([.064, .191, .248, .503], facecolor=DARK)
    ax.set(xlim=(-1860, 1860), ylim=(13.5, .5))
    ax.spines[:].set_visible(False)
    ax.set_yticks(list(ys))
    ax.set_xticks([-1686, -840, 0, 840, 1686], ["−1,686", "−840", "0", "+840", "+1,686"])
    ax.tick_params(colors=MUTED, labelsize=11, length=0, pad=6)
    ax.grid(color=BASE, alpha=.8)
    ax.axvline(0, color=GOLD, lw=1.7)
    ax.scatter([0]*13, ys, s=49, marker="s", c=GOLD, zorder=3)
    ax.plot(xs, ys, lw=2.4, color=TEAL, zorder=4)
    ax.scatter(xs, ys, s=89, color=TEAL, edgecolors=DARK, linewidth=1.4, zorder=5)
    ax.scatter([0], [7], marker="s", s=104, color=GOLD, edgecolors=DARK, zorder=6)
    for x, caption in ((.049, "Row"), (.326, "Shift"), (.395, "New path")):
        note(fig, x, .712, caption, 11.5, MUTED)
    for r, x, n in zip(ys, xs, values, strict=True):
        y = .694-(r-.5)*.503/13
        color = GOLD if not x else TEAL
        note(fig, .365, y, f"{x:+,}" if x else "0", 12.2, color, ha="right", family="monospace")
        note(fig, .475, y, f"{n:,}", 12.2, INK, ha="right", family="monospace")
    note(fig, .044, .111, "Gold marks the original line at step 30,030.", 13, GOLD)
    note(fig, .044, .067, "Replacing all six pairs requires a shift of at least 1,686.", 13, MUTED)


def swap(first, step):
    pivot = first+9*step
    positions = (-37, -31, -6, 6, 31, 37)
    new = [pivot+i*(step//13) for i in positions]
    old = {first+j*step for j in range(13)}
    kept = {first+j*step for j in (0, 1, 2, 3, 4, 5, 9)}
    assert all(map(prime, old)) and new == sorted(set(new))
    assert sums(old) == sums(kept | set(new)) and len(kept | set(new)) == 13
    return new


def swap_panel(fig):
    note(fig, .532, .805, "A swap that preserves five sums", 18, BLUE, "bold")
    note(fig, .532, .761, "Keep seven primes. Move three pairs around row 10.", 13.5, MUTED)
    ax = fig.add_axes([.631, .513, .323, .195])
    ax.set(xlim=(-43, 43), ylim=(-.66, 1.63))
    ax.axis("off")
    for y, xs, color in ((1, (-39, -26, -13, 13, 26, 39), GOLD),
                         (0, (-37, -31, -6, 6, 31, 37), BLUE)):
        ax.hlines(y, -43, 43, color=BASE, lw=2)
        ax.scatter(xs, [y]*6, marker="s", color=color, s=90, zorder=4)
        ax.scatter([0], [y], marker="D", color=INK, s=50, zorder=4)
        for x in xs:
            ax.text(x, y+(.34 if y else -.35), f"{x:+}", color=color, fontsize=11.6,
                    ha="center", va="center", family="monospace")
    for old, new in zip((-39, -26, -13, 13, 26, 39), (-37, -31, -6, 6, 31, 37), strict=True):
        ax.plot([old, new], [1, 0], color=MUTED, lw=1.65)
    ax.plot([0, 0], [1, 0], color=INK, lw=1.4)
    note(fig, .532, .654, "Original", 12, GOLD)
    note(fig, .532, .569, "Swap", 12, BLUE)
    note(fig, .532, .487, "Each unit is one thirteenth of the line’s step.", 12.5, MUTED)
    left = swap(CENTER-6*STEP, STEP)
    right = swap(*SECOND)
    assert [n for n in left if not prime(n)] == [15_118_423, 15_275_503]
    assert all(map(prime, right))
    for x, start, step in ((.532, CENTER-6*STEP, STEP), (.76, *SECOND)):
        note(fig, x, .415, f"Start {start:,}", 14.4, INK, "bold")
        note(fig, x, .38, f"Step {step:,}", 12, MUTED)
    for i, (a, b) in enumerate(zip(left, right, strict=True)):
        y = .331-i*.038
        for x, n in ((.532, a), (.76, b)):
            ok = prime(n)
            assert ok or n % 17 == 0
            note(fig, x, y, f"{n:,}", 12.5, INK if ok else RED, family="monospace")
            note(fig, x+.106, y, "Prime" if ok else "17 divides", 11.6, TEAL if ok else RED)
    note(fig, .532, .068, "11 of 13 prime", 14, RED, "bold")
    note(fig, .76, .068, "All 13 prime", 14, TEAL, "bold")


def main():
    fig = plt.figure(figsize=(17.5, 10.4), facecolor=DARK)
    note(fig, .044, .931, "How far can the 13 primes move and still add up?", 29, INK, "bold")
    note(fig, .044, .875, "Three sums match when the primes, their squares and their cubes add to the same totals. "
         "Five sums include fourth and fifth powers.", 14.2, MUTED)
    path_panel(fig)
    swap_panel(fig)
    fig.savefig(Path(__file__).with_suffix(".png"), dpi=200, facecolor=DARK)
    plt.close(fig)


if __name__ == "__main__":
    main()
