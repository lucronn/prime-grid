"""Draw two exact prime-grid crops showing the spacing threshold at 13."""

from pathlib import Path

from flint import fmpz
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

from prime_line_13 import GAP, START, TWELVE

INK = "#112844"
MUTED = "#445d74"
TINT = "#e5ecf2"
PRIME = "#5c7cae"
RUN = "#006e64"
BLOCK = "#e36a4f"
STOP = "#894222"


def panel(fig, left, first, step, count, caption):
    top = 0.748
    fig.text(left, top+0.061, f"{count} primes   /   step {step:,}",
             size=19, weight="bold", color=INK)
    fig.text(left, top+0.022, caption, size=12.4, color=MUTED)
    width = .443
    cell = width/21
    height = cell*(count+2)*fig.get_figwidth()/fig.get_figheight()
    ax = fig.add_axes([left, top-height, width, height])
    ax.set(xlim=(-6.5, 14.5), ylim=(count+.5, -1.5))
    ax.axis("off")
    for i in range(-1, count+1):
        center = first+step*i
        for offset in range(-6, 7):
            n = center+offset
            prime = bool(fmpz(n).is_prime())
            color = PRIME if prime else TINT
            if n % 13 == 0:
                color = BLOCK
            if offset == 0:
                assert prime == (0 <= i < count)
                color = RUN if prime else (BLOCK if n % 13 == 0 else STOP)
                ax.text(0, i, str(n % 13), size=11, weight="bold",
                        ha="center", va="center", color="white" if color != BLOCK else INK)
                ax.text(7.05, i, f"{center:,}", size=11.8, family="DejaVu Sans Mono",
                        va="center", color=INK if prime else STOP)
            ax.add_patch(Rectangle((offset-.461, i-.461), .922, .922,
                                   linewidth=0, facecolor=color))


def main():
    fig = plt.figure(figsize=(14.4, 9.35), facecolor="white")
    fig.text(.043, .927, "Why a line of 13 primes needs a larger step",
             size=29, weight="bold", color=INK)
    fig.text(.044, .878, "Move right by 1 or down by the step. The center cells show the remainder after division by 13.",
             size=14.2, color=MUTED)
    panel(fig, .044, TWELVE, 2310, 12, "The run uses each nonzero remainder once.")
    panel(fig, .528, START, GAP, 13, "All 13 primes in your column have remainder 3.")
    for left, color, label in [(.044, RUN, "Prime in the run"), (.255, PRIME, "Other prime"),
                               (.423, BLOCK, "Multiple of 13"), (.609, STOP, "Blocked by 29 or 19"),
                               (.823, TINT, "Other composite")]:
        fig.add_artist(Rectangle((left, .182), .012, .0185, transform=fig.transFigure,
                                 facecolor=color, linewidth=0))
        fig.text(left+.017, .191, label, size=11, va="center", color=INK)
    fig.add_artist(plt.Line2D([.044, .966], [.148, .148], transform=fig.transFigure,
                              color="#c7d4df", lw=1))
    fig.text(.044, .097, "At 2,310, multiples of 13 block both ends.", size=14, weight="bold", color=INK)
    fig.text(.044, .055, "Any 13 rows visit every remainder, including zero.", size=12, color=MUTED)
    fig.text(.528, .097, "At 30,030, multiples of 13 stay in one column.", size=14, weight="bold", color=INK)
    fig.text(.528, .055, "Here, factors 29 and 19 stop the run at either end.", size=12, color=MUTED)
    fig.savefig(Path(__file__).with_name("prime_line_13.png"), dpi=220)


if __name__ == "__main__":
    main()
