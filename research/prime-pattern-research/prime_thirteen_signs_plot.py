"""Plot the longest-lived 20-comparison list and its first different match."""
from pathlib import Path

from prime_thirteen_figure import BASE, BLUE, DARK, GOLD, INK, MUTED, TEAL, Circle, Rectangle, plt
from prime_thirteen_signs import BEST, FIRST, START, STEP, fmpz, members, reach, sign_mask


def main():
    chosen = {reach.GROUPS[k][0] for k in members(BEST)}
    compatible = sign_mask(476, 1, 21031)
    assert len(chosen) == 20 and not BEST & ~compatible
    original = [START+i*STEP for i in range(13)]
    rival = [FIRST+i*STEP for i in range(13)]
    factors = [[int(p) for p, e in fmpz(t).factor() for _ in range(e)] for t in rival]
    assert all(len(row) in (1, 2) for row in factors)
    assert sum(len(row) == 1 for row in factors) == 6
    lost = {(i, j) for i, j in reach.YES if
            any(pow(rival[j], p//2, p) != 1 for p in factors[i])}
    assert len(lost) == 21 and not lost.intersection(chosen)
    assert (2, 9) in lost and compatible >> reach.cell(2, 9) & 1
    assert 73 in factors[2] and rival[9] % 73 == 43 and pow(43, 36, 73) == 72
    assert pow(14_630_338, 2, original[2]) == original[9] % original[2]

    fig = plt.figure(figsize=(15.6, 9.9), facecolor=DARK)
    fig.text(.044, .927, "The first repeat of all 20 clues has only six primes",
             color=INK, size=25, weight="bold")
    fig.text(.044, .884, "Each clue asks whether the column value has a square root modulo the row value. "
             "Both lines advance by 30,030.", color=MUTED, size=13.3)
    ax = fig.add_axes([.04, .224, .92, .635])
    ax.set(xlim=(-1.5, 30.4), ylim=(12.55, -1.65))
    ax.axis("off")
    mono = "DejaVu Sans Mono"

    def label(x, y, text, color=MUTED, size=12, ha="center", family=mono):
        ax.text(x, y, text, color=color, fontsize=size, ha=ha, va="center", family=family)

    for x, text in [(14.05, "Row"), (18.1, "Original"), (23.3, "First repeat"), (29.8, "Factorization")]:
        label(x, -1, text, INK, 12.5, "right", "DejaVu Sans")
    for i, factors_i in enumerate(factors):
        color = TEAL if len(factors_i) == 1 else GOLD
        label(i, -1, str(i+1))
        label(-1, i, str(i+1))
        if i % 2 == 0:
            ax.add_patch(Rectangle((13.2, i-.48), 17, .96, fc="#111f34", lw=0))
        label(14.05, i, str(i+1), MUTED, ha="right")
        label(18.1, i, f"{original[i]:,}", INK, 12.7, "right")
        label(23.3, i, f"{rival[i]:,}", color, 12.7, "right")
        label(29.8, i, "Prime" if len(factors_i) == 1 else
              " × ".join(f"{f:,}" for f in factors_i), color, 12.4, "right")
        for j in range(13):
            pair = i, j
            fill = TEAL if pair in chosen else BASE if pair in reach.YES else "#13243a"
            ax.add_patch(Rectangle((j-.457, i-.457), .914, .914, fc=fill, lw=0))
            if pair in lost:
                ax.plot(j, i, marker="x", markersize=10, markeredgewidth=2, color=GOLD)
            elif pair in reach.YES and pair not in chosen:
                ax.add_patch(Circle((j, i), .145, fc=BLUE, lw=0))
            elif i == j:
                ax.plot([j-.18, j+.18], [i+.18, i-.18], color="#506681", lw=1.5)
    ax.add_patch(Rectangle((8.545, 1.545), .91, .91, fc="none", ec=INK, lw=1.7))
    for x, marker, color, text in [
        (.054, "s", TEAL, "20 selected clues match"),
        (.318, "o", BLUE, "46 other comparisons match"),
        (.615, "x", GOLD, "21 comparisons fail on the second line"),
    ]:
        fig.add_artist(plt.Line2D([x], [.166], marker=marker, color=color, markersize=10,
                                  markeredgewidth=2, transform=fig.transFigure))
        fig.text(x+.017, .166, text, color=INK, fontsize=13.3, va="center")
    fig.text(.044, .088, "Try row 3, column 10", color=GOLD, size=15, weight="bold")
    fig.text(.044, .046, "The original passes. On the second line, 73 divides row 3. "
             "Column 10 leaves 43 modulo 73, a remainder no square can give.",
             color=MUTED, size=12.8)
    fig.savefig(Path(__file__).with_suffix(".png"), facecolor=DARK, dpi=240)
    plt.close(fig)


if __name__ == "__main__":
    main()
