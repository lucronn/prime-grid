"""Compare the saved prime square and both retained ordinary-grid leaders."""

from math import gcd
from pathlib import Path

from prime_thirteen_figure import BASE, BLUE, DARK, GOLD, INK, MUTED, TEAL, Rectangle, plt
from prime_thirteen_pixels import pixels
from prime_thirteen_holdout_check import prime

EXAMPLES = ((14_933_623, 30_030, 35), (2_829_529_607, 19_549_530, 30),
            (3_231_516_647, 28_828_800, 27))
COLUMNS = range(-6, 7)


def measure(start, step, total):
    slots = {x for x in COLUMNS if gcd(start+x, 30030) == 1}
    side = {(i, x) for i, x in pixels(start, step) if abs(x) <= 6}
    assert len(side) == total-13
    assert step % 30030 == 0 and len(slots) == 5
    for i in range(13):
        for x in COLUMNS:
            assert prime(start+step*i+x) == (x == 0 or (i, x) in side)
    return slots, side


def draw(fig, left, bottom, title, subtitle, slots, side, matches, flip):
    ax = fig.add_axes([left, bottom, .274, .323])
    ax.set(xlim=(-6.5, 6.5), ylim=(12.5, -.5), aspect="equal")
    ax.axis("off")
    ax.text(-6.5, -3.42, title, color=INK, size=16, weight="bold", va="center")
    ax.text(-6.5, -2.30, subtitle, color=MUTED, size=10.8, va="center")
    for x in COLUMNS:
        label = f"{flip*x:+d}" if x else "0"
        ax.text(x, -1.06, label, color=INK if x in slots else MUTED,
                family="monospace", size=10, va="center", ha="center")
        for i in range(13):
            fill = BASE if x in slots else "#142238"
            if not x:
                fill = TEAL
            elif (i, x) in matches:
                fill = GOLD
            elif (i, x) in side:
                fill = BLUE
            ax.add_patch(Rectangle((x-.45, i-.45), .9, .9, color=fill, lw=0))


def main():
    data = [measure(*row) for row in EXAMPLES]
    slots, original = data[0]
    assert slots == {-6, -2, 0, 4, 6}
    mirrored = []
    for columns, sites in data[1:]:
        assert {-x for x in columns} == slots
        overlaps = [len(original & {(12-i if reverse else i, sign*x) for i, x in sites})
                    for sign in (1, -1) for reverse in (False, True)]
        print("Original, vertical, horizontal, both", overlaps)
        mirrored.append({(i, -x) for i, x in sites})
    common = original.intersection(*mirrored)
    print("Three-way overlaps at zero-based row and original offset", sorted(common))
    fig = plt.figure(figsize=(14.5, 12.3), facecolor=DARK)
    fig.text(.046, .95, "Three 13-prime lines share a mirror pattern", size=29, weight="bold", color=INK)
    fig.text(.047, .91, "Each row adds the step shown. The numbers above each grid are offsets from the center prime.",
             size=15, color=MUTED)
    for idx, ((a, step, total), (columns, sites)) in enumerate(zip(EXAMPLES, data, strict=True)):
        left = .045 + idx*.317
        label = ("Original", "First panel", "Second panel")[idx]
        draw(fig, left, .482, f"{label}  ·  {total} primes", f"First {a:,}    Step {step:,}",
             columns, sites, set(), 1)
        if idx == 0:
            draw(fig, left, .052, "Shared by all three", f"{len(common)} neighboring primes coincide", slots,
                 original, common, 1)
        else:
            aligned = mirrored[idx-1]
            same = original & aligned
            draw(fig, left, .052, "Mirrored left to right",
                 f"{len(original & sites)} matches before reflection, {len(same)} after", slots, aligned, same, -1)
    for x, name, color in ((.046, "Center prime", TEAL), (.24, "Neighboring prime", BLUE),
                           (.472, "Match with original", GOLD), (.718, "Column clear through 13", BASE)):
        fig.add_artist(Rectangle((x, .016), .013, .015, transform=fig.transFigure, color=color))
        fig.text(x+.019, .024, name, size=12, color=INK, va="center")
    fig.savefig(Path(__file__).with_suffix(".png"), dpi=220, facecolor=DARK)
    plt.close(fig)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable overlay checks")
    main()
