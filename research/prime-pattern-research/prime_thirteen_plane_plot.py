"""Show the closest symmetric-pair square and its original prime positions."""

from csv import reader
from pathlib import Path

from prime_thirteen_figure import BASE, DARK, GOLD, INK, MUTED, TEAL, Rectangle, plt
from prime_thirteen_junction_plot import label
from prime_thirteen_plane import LINE, ROWS, midpoint, pairs


def main():
    with Path(__file__).with_name("prime_thirteen_tight.csv").open() as file:
        square = [list(map(int, row)) for row in reader(file)]
    assert tuple(square[i][i] for i in ROWS) == LINE
    assert all(sum(row) == sum(LINE) for row in square)
    fig = plt.figure(figsize=(19, 16), facecolor=DARK)
    label(fig, .04, .944, "A magic square of 169 distinct primes", 32, weight="bold")
    label(fig, .04, .907, f"Every row, column and long diagonal sums to {sum(LINE):,}.", 17, MUTED)
    label(fig, .727, .949, "Original 13 primes", 15, GOLD, weight="bold")
    label(fig, .727, .920, "Six pairs around 15,023,713", 15, TEAL, weight="bold")
    grid = fig.add_axes([.04, .415, .92, .461])
    grid.set(xlim=(0, 13), ylim=(13, 0))
    grid.axis("off")
    offsets = [[] for _ in ROWS]
    for i, row in enumerate(square):
        for j, p in enumerate(row):
            k = midpoint(i, j)
            offsets[k].append(p-LINE[k])
            color, fill = INK, BASE
            if i == j:
                color, fill = GOLD, "#473726"
            elif k == 3:
                color, fill = TEAL, "#0f4949"
            grid.add_patch(Rectangle((j+.012, i+.024), .976, .952, color=fill, lw=0))
            grid.text(j+.5, i+.5, f"{p:,}", size=12.6, va="center", ha="center",
                      color=color, family="monospace", weight="normal" if color == INK else "bold")

    label(fig, .04, .366, "The same primes at their original grid positions", 21, weight="bold")
    label(fig, .04, .336, "Each mark lies at its actual distance from the center prime. The fourth row needs all six available pairs.", 14.5, MUTED)
    plot = fig.add_axes([.126, .067, .825, .238])
    plot.set(xlim=(-1610, 1610), ylim=(12.6, -.6), facecolor=DARK)
    plot.set_yticks(ROWS, [f"{p:,}" for p in LINE])
    ticks = [-1590, -1200, -800, -400, 0, 400, 800, 1200, 1590]
    plot.set_xticks(ticks, [f"{x:+,}".replace("-", "−") if x else "0" for x in ticks])
    plot.tick_params(colors=MUTED, labelsize=12.5, length=0, pad=10)
    plot.get_yticklabels()[3].set_color(TEAL)
    plot.spines[:].set_visible(False)
    plot.grid(axis="x", color=BASE, lw=1)
    plot.axhspan(2.54, 3.46, color="#0f373d", zorder=1)
    for k, available in enumerate(pairs()):
        used = sorted(offsets[k])
        assert len(used) == 13 and used == [-x for x in reversed(used)] and used[-1] <= 1590
        assert set(used[7:]) <= set(available)
        plot.hlines(k, -1590, 1590, color="#264058", lw=.85)
        for x in used:
            color = GOLD if x == 0 else TEAL if k == 3 else INK
            plot.vlines(x, k-.32, k+.32, colors=color, zorder=3, linewidths=1.25)
    label(fig, .04, .018, "Fourth row     15,023,713  ±  216, 414, 420, 1,254, 1,326 and 1,590", 14.5, TEAL)
    fig.savefig(Path(__file__).with_suffix(".png"), facecolor=DARK, dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    main()
