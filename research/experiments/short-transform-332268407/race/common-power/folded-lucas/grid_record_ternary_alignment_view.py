"""Plot the seven-step small-factor pattern using the live Prime Grid functions."""
from flint import ctx
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

from grid_proth_patterns import AMBER, BG, DARK, GREEN, MUTED, TEAL, WHITE
from grid_record_ternary_alignment import compare, patterns, scaled
from grid_record_ternary_view import with_grid_fonts
from mersenne_grid_selection import GRID

OUTPUT = GRID.with_name("Seven steps in Prime Grid.png")


def draw(fonts):
    signatures = patterns()
    summary = compare()
    checks = scaled()
    fig = plt.figure(figsize=(15, 10), facecolor=BG)
    ax = fig.add_axes((0, 0, 1, 1), xlim=(0, 1500), ylim=(1000, 0))
    ax.set_axis_off()

    def text(x, y, value, size=13, color=WHITE, bold=False, align="left"):
        ax.text(x, y, value, ha=align, va="center", color=color, fontsize=size,
                fontproperties=fonts[int(bold)])

    def box(x, y, w, h, color):
        ax.add_patch(Rectangle((x, y), w, h, facecolor=color, linewidth=0))

    text(52, 56, "A seven-step pattern in Prime Grid", 27, bold=True)
    text(53, 111, "Each step extends a number along the same branch of the grid’s representation tree. The factor 7 repeats every seven steps.", 14, MUTED)
    box(54, 148, 1392, 1, "#344d68")
    text(54, 190, "15 patterns among 803 starting primes", 16, bold=True)
    text(54, 232, "Extension length modulo 7", 13, MUTED)
    text(604, 232, "Primes", 13, MUTED, align="right")
    for j in range(7):
        color = GREEN if j == 0 else AMBER if j == 2 else WHITE
        text(84+j*65, 275, str(j), 14, color, True, "center")
    ordered = sorted(signatures, key=lambda s: (len(s), s))
    for i, pattern in enumerate(ordered):
        y = 303+33*i
        for j in range(7):
            box(54+65*j, y, 60, 28, AMBER if j in pattern else DARK)
        text(603, y+14, str(signatures[pattern]), 12.3, align="right")
    for j in range(7):
        total = sum(count for s, count in signatures.items() if j in s)
        color = GREEN if j == 0 else AMBER if j == 2 else WHITE
        text(84+j*65, 828, str(total), 13.3, color, True, "center")
    text(604, 828, "Removed", 12.2, MUTED, align="right")
    for x, shade, label in ((54, AMBER, "Divisible by 7"), (281, DARK, "Survives this check")):
        box(x, 868, 22, 22, shade)
        text(x+34, 879, label, 13)
    text(54, 935, "Each row groups primes with the same blocked steps.", 12.5, MUTED)

    box(656, 183, 1, 764, "#344d68")
    text(701, 190, "How many passed trial division through 65,535?", 16, bold=True)
    text(701, 235, "Starting primes 2ᵉ − t². Bars show the share passing. Labels give counts.", 12.6, MUTED)
    for x, shade, label in ((702, TEAL, "172,186,884 steps"), (1020, GREEN, "169,513,344 steps")):
        box(x, 273, 21, 15, shade)
        text(x+33, 280, label, 12.7)
    for i, (e, n, base, _, aligned, _) in enumerate(summary):
        y = 341+69*i
        text(701, y+3, f"e = {e}", 13.5, bold=True)
        text(798, y+3, f"{n:,} primes", 12.3, MUTED)
        for delta, count, shade in ((-16, base, TEAL), (8, aligned, GREEN)):
            length = 795*count/n
            box(966, y+delta, length, 15, shade)
            text(977+length, y+delta+7, f"{count:,}", 11.3, shade, True)
    box(701, 679, 744, 1, "#344d68")
    totals = [sum(row[i] for row in summary) for i in (1, 2, 4)]
    text(701, 722, f"{totals[1]:,} → {totals[2]:,} survivors from {totals[0]:,} starting primes", 16.7, GREEN, True)
    text(702, 769, "Each survivor still needs a primality test.", 13, MUTED)
    text(701, 834, "Primality after screening at smaller sizes", 15, bold=True)
    control = checks[0]+checks[2]
    for i, (label, counts, color) in enumerate((("Two steps either side", control, TEAL),
                                                 ("Multiples of seven", checks[1], GREEN))):
        y = 889+42*i
        text(702, y, label, 13, color)
        text(1036, y, f"{counts[2]:,} of {counts[1]:,} prime", 13)
        text(1434, y, f"{counts[2]/counts[1]:.2%}", 14, color, True, "right")
    fig.savefig(OUTPUT, dpi=240, facecolor=BG)
    plt.close(fig)
    print(OUTPUT)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    with_grid_fonts(draw)
