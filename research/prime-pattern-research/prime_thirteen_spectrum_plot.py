"""Show the four pictures left by the 64 long diagonal parity counts."""

from pathlib import Path

from prime_thirteen_figure import DARK, GOLD, INK, MUTED, TEAL, Rectangle, plt
from prime_thirteen_spectrum import FIRST, ROWS, STEP, coordinates, five_columns, image, spectrum


FAINT = "#1a2b43"
RAIL = "#493a29"
PINK = "#ff9ca5"


def panel(fig, left, grid, actual):
    pairs = [r for r in range(9) if grid[-1] >> r & 1 and grid[0] >> (r+4) & 1]
    color = TEAL if actual else PINK
    count = len(coordinates(grid))
    population = f"{count} primes" if actual else f"{count} marks"
    fig.text(left, .793, population, color=INK, size=17, weight="bold")
    fig.text(left, .762, f"{grid[3].bit_count()} in the middle", color=MUTED, size=13)
    ax = fig.add_axes([left, .353, .206, .393], aspect="equal")
    ax.set(xlim=(-.5, 12.5), ylim=(12.5, -.5))
    ax.set_facecolor(DARK)
    ax.set_xticks([0, 4, 6, 10, 12], ["−6", "−2", "0", "+4", "+6"])
    ax.set_yticks(ROWS, [str(r+1) for r in ROWS])
    ax.tick_params(length=0, labelsize=10, pad=5, colors=MUTED)
    ax.spines[:].set_visible(False)
    for r in ROWS:
        for j in ROWS:
            fill = RAIL if j == 6 else FAINT
            if not j % 2 and grid[j//2] >> r & 1:
                fill = GOLD if j == 6 else INK
            ax.add_patch(Rectangle((j-.45, r-.45), .9, .9, color=fill, lw=0))
    for r in pairs:
        ax.plot([12, 0], [r, r+4], color=DARK, lw=4.5, zorder=3)
        ax.plot([12, 0], [r, r+4], color=color, lw=2.2, zorder=4)
        ax.scatter([12, 0], [r, r+4], marker="s", color=color, s=113,
                   linewidth=1.3, edgecolor=DARK, zorder=5)
        if actual:
            assert grid[3] >> (r+2) & 1
            ax.scatter([6], [r+2], marker="o", color=GOLD, s=95,
                       linewidth=1.5, edgecolor=DARK, zorder=5)
    result = "2 pairs  ·  even" if len(pairs) == 2 else "1 pair  ·  odd"
    assert len(pairs) == (2 if actual else 1)
    fig.text(left+.103, .297, result, color=color, ha="center", size=15, weight="bold")


def chart(fig, records):
    fig.text(.046, .215, "64 shared gap parities", size=16, weight="bold", color=INK)
    fig.text(.303, .215, "0 even      1 odd", size=13, color=MUTED)
    ax = fig.add_axes([.083, .064, .404, .114])
    ax.set(xlim=(-.5, 16.5), ylim=(3.5, -.5))
    ax.axis("off")
    for row, w in enumerate((6, 8, 10, 12)):
        ax.text(-1.02, row, f"{w} cols", color=INK, size=11, va="center", ha="right")
        for d in range(-12, 13):
            if abs(d) < 5:
                continue
            idx = -d-5 if d < 0 else d+4
            odd = records[w//2] >> (12+d) & 1
            ax.add_patch(Rectangle((idx-.46, row-.45), .92, .9,
                                   lw=0, color=TEAL if odd else "#324965"))
            ax.text(idx, row, str(odd), color=DARK if odd else INK,
                    weight="bold", size=10.5, ha="center", va="center")
    fig.text(.083, .030, "Left pixel 5–12 rows higher", color=MUTED, size=11.5)
    fig.text(.301, .030, "Left pixel 5–12 rows lower", color=MUTED, size=11.5)


def main():
    original = image(FIRST, STEP)[::2]
    records = spectrum(original)
    solutions = list(five_columns(records, 4))
    assert len(solutions) == 4
    solutions.sort(key=lambda g: (len(coordinates(g)), g[3].bit_count()), reverse=True)
    assert solutions[0] == original
    fig = plt.figure(figsize=(18, 10), facecolor=DARK)
    fig.text(.044, .923, "One diagonal gap identifies the 13-prime line",
             size=30, color=INK, weight="bold")
    fig.text(.046, .871, "Each diagonal runs 4 rows down and 12 columns left. "
             "Only the original grid has an even number of these pairs.", size=16, color=MUTED)
    for i, grid in enumerate(solutions):
        panel(fig, .046+i*.235, grid, i == 0)
    chart(fig, records)
    fig.text(.534, .215, "The two prime pairs at a gap of 120,108",
             size=16, color=TEAL, weight="bold")
    for i, r in enumerate((0, 8)):
        small, large = FIRST+r*STEP+6, FIRST+(r+4)*STEP-6
        assert large-small == 120108
        fig.text(.534, .153-i*.049, f"{small:,}   →   {large:,}", family="monospace",
                 size=16, color=INK)
        fig.text(.838, .153-i*.049, f"Rows {r+1} and {r+5}", size=13, color=MUTED)
    fig.text(.534, .033, "4 × 30,030 − 12 = 120,108", size=15, color=GOLD)
    fig.savefig(Path(__file__).with_suffix(".png"), facecolor=DARK, dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    main()
