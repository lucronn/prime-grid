"""Plot actual prime displacements and the longest run in the 40-curve census."""
from csv import DictReader
from pathlib import Path

from matplotlib.patches import Rectangle

from prime_thirteen_figure import BASE, BLUE, DARK, GOLD, INK, MUTED, TEAL, plt
from prime_thirteen_arcs_replay import Arc, RADIUS, ROWS, check_extensions, divisor

ROSE = "#ff9293"
FOLDER = Path(__file__).parent


def label(fig, x, y, text, size, color=INK, weight="normal", **kwargs):
    fig.text(x, y, text, color=color, weight=weight, va="center", fontsize=size, **kwargs)


def panel(fig, x, low, high, ticks):
    ax = fig.add_axes((x, .182, .268, .602), facecolor=DARK)
    ax.set(xlim=(low, high), ylim=(8.6, -9.6))
    ax.set_xticks(ticks, [f"{n:,}" for n in ticks], color=MUTED, fontsize=11)
    ax.tick_params(axis="x", length=0, pad=9)
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)
    for i in range(-9, 9):
        ax.axhline(i, color=BASE, lw=.7)
    for tick in ticks:
        ax.axvline(tick, lw=.8 if tick else 1.6, color=BASE if tick else BLUE)
    ax.scatter([0]*13, list(ROWS), marker="s", s=34, color=BLUE, zorder=3)
    return ax


def trace(ax, arc, first, last, color):
    t = [first+i/50 for i in range(50*(last-first)+1)]
    ax.plot([arc.shift(i) for i in t], t, lw=1.9, color=color, alpha=.94, zorder=4)
    for i in range(first, last+1):
        assert divisor(arc.at(i)) == 0
        tint = ROSE if abs(arc.shift(i)) > RADIUS else color
        ax.scatter(arc.shift(i), i, marker="o", s=53, color=tint, ec=DARK, lw=.9, zorder=5)


def main():
    with (FOLDER/"prime_thirteen_arcs_replay.csv").open() as data:
        curves = [Arc(*map(int, (r["h"], r["s"], r["c"]))) for r in DictReader(data)]
    assert curves == sorted(curves, key=Arc.radius) and len(curves) == 40
    first, second = curves[:2]
    longest, = [p for p in curves if sum(check_extensions(p)[1]) == 5]
    assert check_extensions(first)[1] == (0, 2) and check_extensions(second)[1] == (0, 0)
    assert check_extensions(longest) == ((1, 2), (3, 2))
    assert first.at(2) == second.at(2) == 15170821
    fig = plt.figure(figsize=(18, 11), facecolor=DARK)
    label(fig, .041, .943, "Forty prime curves around the original thirteen", 27, weight="bold")
    label(fig, .042, .895, "Blue squares mark the original primes, spaced 30,030 apart. The horizontal axes show each new prime’s offset from that line.", 15, MUTED)
    label(fig, .078, .837, "The two closest curves", 17, weight="bold")
    label(fig, .549, .837, "The longest run", 17, weight="bold")
    label(fig, .081, .801, "Gaps grow by 118", 12, TEAL, "bold")
    label(fig, .213, .801, "Gaps grow by 178", 12, GOLD, "bold")
    label(fig, .55, .801, "Gaps shrink by 86", 12, TEAL, "bold")
    label(fig, .788, .801, "18 primes", 12, TEAL, "bold", ha="right")
    label(fig, .478, .801, "Closest curve", 12, MUTED, "bold", ha="right")
    label(fig, .953, .801, "Longest run", 12, MUTED, "bold", ha="right")
    first_ax = panel(fig, .077, -3650, 2300, [-3000,-2000,-1000,0,1000,2000])
    long_ax = panel(fig, .55, -20200, 5000, [-18000,-12000,-6000,0,4000])
    long_ax.axvspan(-20200, -RADIUS, facecolor=ROSE, alpha=.11)
    long_ax.axvline(-RADIUS, ls="--", lw=1.2, color=ROSE)
    trace(first_ax, second, -6, 6, GOLD)
    trace(first_ax, first, -6, 8, TEAL)
    trace(long_ax, longest, -9, 8, TEAL)
    first_ax.scatter(first.shift(2), 2, marker="o", s=145, fc=INK, ec=DARK, lw=1.5, zorder=6)
    first_ax.annotate("Shared prime", xy=(first.shift(2)+75, 2), xytext=(-2180, 1.6),
                      color=INK, fontsize=12, ha="left",
                      arrowprops=dict(arrowstyle="-", color=INK, shrinkB=6))
    first_ax.text(-3520, -8.75, "3,086 and 3,116", color=INK, fontsize=16, weight="bold")
    first_ax.text(-3520, -7.77, "Largest offsets in the 13 rows", color=MUTED, fontsize=12)
    for i in range(-9, 9):
        baseline = .182 + .602*(8.6-i)/18.2
        if i in ROWS:
            for x in (.049, .522):
                label(fig, x, baseline, str(i+7), 11, BLUE, "bold", ha="right")
        else:
            label(fig, .522, baseline, str(i+7), 11, MUTED, ha="right")
            if i > 6:
                label(fig, .049, baseline, str(i+7), 11, MUTED, ha="right")
        if i >= -6:
            if i == 2:
                fig.add_artist(Rectangle((.365, baseline-.015), .12, .03, fc="#174343", lw=0))
            label(fig, .478, baseline, f"{first.at(i):,}", 13, INK if i == 2 else TEAL,
                  "bold" if i == 2 else "normal", family="monospace", ha="right")
        label(fig, .953, baseline, f"{longest.at(i):,}", 13,
              ROSE if abs(longest.shift(i)) > RADIUS else TEAL,
              family="monospace", ha="right")
    label(fig, .078, .098, "15,170,821 is on both curves in row 9.", 15, INK, "bold")
    label(fig, .078, .057, "The closer curve continues for two more primes.", 13, MUTED)
    label(fig, .55, .098, "16 primes stay within the original row width.", 15, INK, "bold")
    label(fig, .55, .057, "Two earlier primes lie beyond the dashed boundary.", 13, MUTED)
    fig.savefig(FOLDER/"prime_thirteen_arcs.png", dpi=200, facecolor=DARK)


if __name__ == "__main__":
    main()
