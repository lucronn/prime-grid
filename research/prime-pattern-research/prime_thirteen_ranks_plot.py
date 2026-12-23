"""Verify the local prime lists directly, then plot both straight rank fits."""
from bisect import bisect_left
from pathlib import Path

from flint import fmpz

from prime_thirteen_figure import BASE, DARK, GOLD, INK, MUTED, TEAL, Rectangle, plt
from prime_line_13 import GAP, START

ROWS = range(13)
FORCING = (8, 9, 12)
MONO = "DejaVu Sans Mono"


def local_check():
    original = [START+i*GAP for i in ROWS]
    local = [n for n in range(START-1000, original[-1]+1001, 2) if fmpz(n).is_prime()]
    pos = [bisect_left(local, p) for p in original]
    assert [local[i] for i in pos] == original
    # Use the census only for the absolute numbering of the first prime.
    base = 966_704-pos[0]
    ranks = [i+base for i in pos]
    assert ranks[6] == 977_585 and ranks[-1] == 988_495
    # Search from the adjacent ninth and tenth rows. For the last test
    # impose the value bound alone, without restricting rank changes.
    winners = []
    for limit, bound in [(22, 498), (23, 456), (24, 444), (25, 434), (None, 426)]:
        def allowed(i, t):
            return (0 <= t < len(local) and abs(local[t]-original[i]) <= bound
                    and (limit is None or abs(t-pos[i]) <= limit))

        def choices(i):
            begin = bisect_left(local, original[i]-bound)
            end = bisect_left(local, original[i]+bound+1)
            return [t for t in range(begin, end) if allowed(i, t)]

        found = []
        for nine in choices(8):
            for ten in choices(9):
                step = ten-nine
                line = [nine+(j-8)*step for j in ROWS]
                if allowed(12, line[12]):
                    found.append(line)
        line, = found
        assert all(allowed(i, line[i]) for i in ROWS)
        assert max(abs(local[line[i]]-original[i]) for i in FORCING) == bound
        assert max(abs(line[i]-pos[i]) for i in ROWS) == (limit or 26)
        winners.append([x+base for x in line])
        print("Step, start rank, center prime", line[1]-line[0], line[0]+base, local[line[6]])
    assert winners[0][6] == winners[-1][6] == ranks[6]
    return original, ranks, winners[0], winners[-1]


def main():
    original, ranks, rank_fit, value_fit = local_check()
    fig = plt.figure(figsize=(16.6, 11.2), facecolor=DARK)
    fig.text(.05, .928, "Two ways to space the primes meet at 15,113,803",
             color=INK, size=28, weight="bold")
    fig.text(.051, .878, "The original primes are 30,030 apart. Each new list takes a fixed step through the primes in order.",
             color=MUTED, size=15)
    fig.text(.051, .813, "●   Every 1,815th prime", color=TEAL, size=17, weight="bold")
    fig.text(.051, .776, "Smallest maximum move in rank     22 places", color=INK, size=14)
    fig.text(.535, .813, "◆   Every 1,814th prime", color=GOLD, size=17, weight="bold")
    fig.text(.535, .776, "Smallest maximum move in value     426", color=INK, size=14)
    ax = fig.add_axes([.045, .175, .91, .567])
    ax.set(xlim=(-77, 28), ylim=(13.5, -1.65))
    ax.axis("off")

    def text(x, y, s, color=MUTED, align="right", size=13, family=MONO, weight="normal"):
        ax.text(x, y, s, color=color, ha=align, va="center", size=size, family=family, weight=weight)

    for x, label in [(-73, "Row"), (-60, "Prime"), (-49.5, "Rank"), (-39, "Rank gap")]:
        text(x, -1, label, INK, size=14, family="DejaVu Sans", weight="bold")
    text(-2, -1, "Move from the original rank", INK, "center", 14, "DejaVu Sans", "bold")
    for i in ROWS:
        shade = "#183948" if i == 6 else ("#11223a" if i % 2 == 0 else DARK)
        ax.add_patch(Rectangle((-76.9, i-.48), 104.8, .96, fc=shade, ec="none"))
        if i in FORCING:
            ax.add_patch(Rectangle((-76.9, i-.43), .22, .86, fc=GOLD, ec="none"))
        ink = TEAL if i == 6 else INK
        text(-73, i, str(i+1), GOLD if i in FORCING else MUTED)
        text(-60, i, f"{original[i]:,}", ink, size=14)
        text(-49.5, i, f"{ranks[i]:,}", ink)
        text(-39, i, f"{ranks[i]-ranks[i-1]:,}" if i else "—", ink)
    for x in range(-25, 26, 5):
        ax.plot([x, x], [-.46, 12.46], lw=1.1 if x == 0 else .7,
                color="#648698" if x == 0 else BASE)
        text(x, 12.99, f"{x:+d}" if x else "0", INK if x == 0 else MUTED, "center", 11)
    for i in ROWS:
        a, b = rank_fit[i]-ranks[i], value_fit[i]-ranks[i]
        if i == 6:
            ax.scatter(0, i, marker="D", c=GOLD, s=158, zorder=4)
            ax.scatter(0, i, c=TEAL, s=58, edgecolors=DARK, zorder=5)
            text(2, i, "Same prime in both lists", INK, "left", 13, "DejaVu Sans", "bold")
            continue
        ax.plot([a, b], [i, i], color="#849ab0", lw=2.3)
        ax.scatter(a, i, s=70, color=TEAL, zorder=3)
        ax.scatter(b, i, s=60, marker="D", color=GOLD, zorder=3)
        for x, color in [(a, TEAL), (b, GOLD)]:
            direction = 1 if x == max(a, b) else -1
            text(x+direction, i, f"{x:+d}" if x else "0", color, "left" if direction > 0 else "right", 11)
    fig.text(.051, .113, "Rows 9, 10 and 13 alone determine both lists.", color=GOLD, size=16, weight="bold")
    fig.text(.051, .067, "Among 596 lines of 13 primes through 536,838,145, only this one has two unique best fits that both keep the middle prime.",
             color=MUTED, size=13)
    fig.savefig(Path(__file__).with_suffix(".png"), dpi=250)


if __name__ == "__main__":
    main()
