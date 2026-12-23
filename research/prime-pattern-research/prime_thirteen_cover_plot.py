"""Show the unique 34-site solution touching just ten of the 38 line primes."""
from pathlib import Path

from prime_thirteen_cover import (
    A, B, AXES, GAP, GRID, HUB, LINE, MODULI, PERIOD, PIVOT, THREE,
    is_prime, marked, minimum, residues,
)
from prime_thirteen_junction_plot import (
    BASE, DARK, GOLD, INK, LILAC, MUTED, RULE, TEAL, label, pixel, plt,
)


def panel(fig, left, title, subtitle, positions, chosen, marks):
    label(fig, left, .792, title, 17.5, weight="bold")
    label(fig, left, .755, subtitle, 12.8, MUTED)
    ax = fig.add_axes([left-.008, .312, .305, .426])
    ax.set(xlim=(-1.8, 12.65), ylim=(12.65, -1.6), aspect="equal")
    ax.axis("off")
    for i in range(13):
        col = i-6 if title == "Original square" else i+1
        ax.text(i, -1, str(col), color=MUTED, size=10.5, ha="center", va="center")
        ax.text(-1.08, i, str(i+1), color=MUTED, size=10.5, ha="center", va="center")
        for row in range(13):
            offset = positions[i, row]
            if offset in LINE:
                pixel(ax, i, row, "#383357", "×", LILAC)
            elif offset in chosen:
                pixel(ax, i, row, GOLD if offset in AXES else TEAL)
            else:
                pixel(ax, i, row, BASE)
                if offset in marks:
                    ax.plot(i, row, "o", color="#71829d", markersize=4.6)


def thirteen(marks, original):
    chosen = {(row-8)*GAP+col for row, col in (
        (1, -6), (1, -2), (7, -2), (7, 4), (9, 4), (9, 6), (11, 6), (12, 4), (12, 6), (13, -6))}
    chosen.update((row-1)*B+(col-8)*GAP for row, col in ((9, 9), (12, 2), (12, 9)))
    assert chosen in minimum(THREE, marks-AXES, MODULI, 13)
    numbers = {z: i for i, z in enumerate(sorted(chosen), 1)}
    duties = {q: {z: -z % q for z in chosen if -z % q in residues(THREE, q)} for q in (29, 31)}
    assert duties[29].keys() & duties[31].keys() == {HUB}
    fig = plt.figure(figsize=(17.2, 9.8), facecolor=DARK)
    label(fig, .038, .913, "Why 13 extra primes are enough", 27, weight="bold")
    label(fig, .038, .856, "Start with 13 primes on each of the three lines. The 37 distinct primes leave ten alternative remainders at 29 and four at 31.",
          14, MUTED)
    other = {(i, j): (i-7)*GAP+j*B for i in range(13) for j in range(13)}
    for left, title, grid in ((.038, "Original square", original), (.354, "Grid B", other)):
        label(fig, left, .768, title, 18, weight="bold")
        ax = fig.add_axes([left-.008, .236, .301, .496])
        ax.set(xlim=(-1.65, 12.65), ylim=(12.65, -1.65), aspect="equal")
        ax.axis("off")
        for i in range(13):
            ax.text(i, -1.06, str(i-6 if grid is original else i+1),
                    ha="center", va="center", size=11, color=MUTED)
            ax.text(-1.05, i, str(i+1), ha="center", va="center", size=11, color=MUTED)
            for row in range(13):
                z = grid[i, row]
                if z in chosen:
                    pixel(ax, i, row, GOLD if z == HUB else TEAL, str(numbers[z]))
                else:
                    pixel(ax, i, row, LILAC if z in THREE else BASE)
    label(fig, .681, .768, "Remainders ruled out", 18, weight="bold")
    for x, text in ((.696, "Site"), (.887, "mod 29"), (.949, "mod 31")):
        label(fig, x, .713, text, 11.5, MUTED, ha="center")
    label(fig, .783, .713, "Extra prime", 11.5, MUTED, ha="center")
    for z, i in numbers.items():
        color = GOLD if z == HUB else TEAL
        y = .703-i*.0354
        label(fig, .696, y, str(i), 12.2, color, weight="bold", ha="center")
        label(fig, .850, y, f"{PIVOT+z:,}", 12, GOLD if z == HUB else INK, family="monospace", ha="right")
        for q, x in ((29, .887), (31, .949)):
            label(fig, x, y, str(duties[q].get(z, "–")), 12.5, color if z in duties[q] else RULE,
                  ha="center", weight="bold")
    fig.add_artist(plt.Line2D([.038, .962], [.19, .19], color=RULE, lw=1))
    label(fig, .038, .13, "Site 6 does two jobs", 18, GOLD, weight="bold")
    label(fig, .248, .13, "15,173,869 rules out 8 modulo 29 and 3 modulo 31. It is the only side prime that covers both lists.",
          14, INK)
    label(fig, .038, .065, "Purple marks the given lines. This solution uses ten neighbors from the original square and three from B. Only the line itself is needed from A.",
          13.4, MUTED)
    fig.savefig(Path(__file__).with_name("prime_thirteen_side.png"), dpi=220)
    plt.close(fig)


def main():
    distant, nearby = marked()
    marks = AXES | distant | nearby
    hidden = minimum(set(), marks-LINE, MODULI, 34)
    chosen, = (s for s in hidden if len(s & AXES) == 10)
    original = {(col+6, row-1): z-GAP for z, (row, col) in GRID.items()}
    thirteen(marks, original)
    fig = plt.figure(figsize=(16.2, 10.8), facecolor=DARK)
    label(fig, .042, .924, "Locating the 13 primes with their entire line hidden", 26, weight="bold")
    label(fig, .042, .872, "The same 13 hidden positions (×) run down the center at left and across the top of both other grids.",
          15, INK)
    for left, text, color in ((.042, "24 off-line clues", TEAL), (.24, "10 clues on lines A and B", GOLD),
                              (.502, "×  Hidden line", LILAC), (.678, "•  Other observed primes", MUTED)):
        label(fig, left, .833, text, 13.8, color, weight="bold")
    panel(fig, .042, "Original square", "8 clues   ·   Center column hidden", original, chosen, marks)
    for step, name, left in ((A, "A", .362), (B, "B", .680)):
        grid = {(i, r): (i-7)*GAP+r*step for i in range(13) for r in range(13)}
        count = len(chosen.intersection(grid.values()))
        on = len(chosen.intersection(grid.values(), AXES))
        panel(fig, left, "Grid "+name, f"{count} clues   ·   {on} on column 8", grid, chosen, marks)

    fig.add_artist(plt.Line2D([.042, .958], [.286, .286], color=RULE, lw=1))
    label(fig, .042, .234, "Only one placement passes the small-prime checks inside the original grid", 19, weight="bold")
    label(fig, .042, .193, "Testing divisors through 31 leaves the eighth term at 15,143,833. The next passing placement lies beyond the grid.",
          14.1, MUTED)
    ax = fig.add_axes([.042, .039, .916, .122])
    ax.set(xlim=(-8.3, 21.4), ylim=(3, -.8))
    ax.axis("off")
    for y, center, title in ((0, PIVOT, "Original"), (1.65, PIVOT+3*PERIOD, "Next pass")):
        ax.text(-8.3, y, title, color=INK, size=14, va="center", weight="bold")
        ax.text(-5.1, y, f"{center:,}", color=MUTED, size=13, va="center", family="monospace")
        primes = [is_prime(center+z) for z in sorted(LINE)]
        for i, prime in enumerate(primes):
            pixel(ax, i, y, TEAL if prime else BASE, str(i+1) if prime else None)
        clues = sum(is_prime(center+z) for z in chosen)
        ax.text(13.4, y, f"{sum(primes)} of 13 on the line", color=TEAL, size=13.2, va="center", weight="bold")
        ax.text(21.4, y, f"{clues} of 34 clues prime", color=INK, size=13.2, va="center", ha="right")
    fig.savefig(Path(__file__).with_name("prime_thirteen_cover.png"), dpi=220)
    plt.close(fig)


if __name__ == "__main__":
    main()
