"""Plot the center membership test on the saved and hardest prime lines."""
from collections import Counter
from pathlib import Path

from matplotlib.patches import Rectangle

from prime_thirteen_figure import BASE, BLUE, DARK, GOLD, INK, MUTED, TEAL, plt
from prime_thirteen_endings_examples import LINE, PAIRS, check_extreme, runs, totals, widths


def label(fig, x, y, value, size=13, color=INK, weight="normal", **kwargs):
    fig.text(x, y, value, fontsize=size, color=color, weight=weight, va="center", **kwargs)


def comparison(fig, line, pair, k, x, title):
    a, b = pair
    xrow, xnumber, xa, xb = x+.015, x+.177, x+.214, x+.256
    label(fig, x, .782, title, 17, weight="bold")
    label(fig, x, .737, f"Step {line[1]-line[0]:,}", 13, MUTED)
    for pos, text, color, align in ((xrow, "Row", MUTED, "center"), (xnumber, "Prime", MUTED, "right"),
                                    (xa, "A", TEAL, "center"), (xb, "B", GOLD, "center")):
        label(fig, pos, .678, text, 12, color, "bold", ha=align)
    for i, p in enumerate(line, 1):
        y = .641-(i-1)*.032
        color = TEAL if i in a else GOLD if i in b else MUTED
        if i == 7:
            fig.add_artist(Rectangle((x-.004, y-.016), .278, .032, color="#123c49", lw=0, zorder=0))
        label(fig, xrow, y, i, 12, color, ha="center")
        label(fig, xnumber, y, f"{p:,}", 13, color, "bold" if i == 7 else "normal",
              ha="right", family="monospace")
        for pos, group, tint in ((xa, a, TEAL), (xb, b, GOLD)):
            fig.add_artist(Rectangle((pos-.0072, y-.012), .0144, .024,
                                     color=tint if i in group else BASE, lw=0))
    first, second = totals(line, a), totals(line, b)
    assert first[0] == second[0]
    label(fig, x, .199, f"Both sums equal {first[0]:,}", 13)
    for y, name, total, color in ((.143, "A", first[2], TEAL), (.101, "B", second[2], GOLD)):
        ending = str(total)[-k:]
        label(fig, x, y, name, 14, color, "bold")
        label(fig, x+.035, y, "…", 18, MUTED)
        label(fig, x+.069, y, ending[0], 18, color, "bold", family="monospace")
        label(fig, x+.087, y, ending[1:], 18, INK, family="monospace")


def main():
    results = {line: widths(line)[0] for panel in runs() for line in panel}
    hist = Counter(results.values())
    hardest = max(results, key=results.get)
    assert hist[results[hardest]] == 1 and len(results) == 596
    pair = check_extreme(hardest, results[hardest])[0]
    fig = plt.figure(figsize=(16, 9.6), facecolor=DARK)
    label(fig, .045, .924, "How many digits reveal the middle prime?", 28, weight="bold")
    label(fig, .045, .861, "Add the cubes of the selected primes. Only A includes row 7. "
          "Read each ending from the right until the colors differ.", 15, MUTED)
    comparison(fig, LINE, PAIRS[1][1:], results[LINE], .045, "Your 13 primes")
    comparison(fig, hardest, pair, results[hardest], .363, "The longest tie")
    label(fig, .682, .782, "All 596 lines", 17, weight="bold")
    label(fig, .682, .737, "Minimum digits for every selection", 13, MUTED)
    for i, (k, count) in enumerate(sorted(hist.items())):
        y = .642-i*.061
        color = TEAL if k == results[LINE] else GOLD if k == results[hardest] else BLUE
        label(fig, .704, y, k, 13, color, "bold", ha="right")
        fig.add_artist(Rectangle((.72, y-.012), .18*count/max(hist.values()), .024, color=color, lw=0))
        label(fig, .951, y, count, 13, INK, ha="right", family="monospace")
    label(fig, .682, .196, "Five digits fail on every line.", 14, weight="bold")
    label(fig, .682, .143, "Six suffice on 196 lines, including", 13, MUTED)
    label(fig, .682, .101, "the one centered on 15,113,803.", 13, MUTED)
    fig.savefig(Path(__file__).with_suffix(".png"), dpi=180, facecolor=DARK)


if __name__ == "__main__":
    main()
