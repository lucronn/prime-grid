"""Draw the early and terminal three-trit grids from the saved Prime Grid pixels."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Rectangle
import numpy as np

from grid_proth_diagonal import diagonal, scaled


def draw(samples, near):
    output = Path.home()/"Pictures/Prime Grid/Diagonal overlap test.png"
    background = "#07111e"
    white, muted = "#f0f6ff", "#adbed3"
    slate, blue, gold, green = "#233449", "#70b9fc", "#ffb750", "#5bf59b"
    colors = [slate, gold, blue, green]
    fig = plt.figure(figsize=(16, 8.3), facecolor=background)
    def label(x, y, text, size, color=white, bold=False, **opts):
        fig.text(x, y, text, fontsize=size, color=color,
                 fontweight="bold" if bold else "normal", va="center", **opts)

    ordered = np.argsort([s[0] for s in samples])
    primes = np.array([s[-1] for s in samples])[ordered]
    label(.045, .925, "When does the diagonal reveal the primes?", 26, bold=True)
    label(.045, .855, "The center diagonal advances by 32,768. Each panel shows the same 3,636 Proth numbers in increasing order.", 14, muted)
    for x, name, color in zip([.046, .264, .499, .749],
                              ["Prime with a match", "Prime missed", "Composite with a match", "Other composite"],
                              [green, blue, gold, slate]):
        fig.add_artist(Rectangle((x, .765), .011, .021, facecolor=color, transform=fig.transFigure))
        label(x+.018, .776, name, 12.5)
    for x, heading, shift in [(.045, "One squaring early", -2), (.528, "After the final squaring", -1)]:
        hits = near[ordered, shift] % 27 == 0
        codes = primes.astype(int)*2+hits
        label(x, .686, heading, 17, bold=True)
        ax = fig.add_axes([x, .347, .427, .295])
        ax.imshow(codes.reshape(36, 101), cmap=ListedColormap(colors), vmin=0, vmax=3,
                  interpolation="nearest", aspect="auto")
        ax.set_xticks(np.arange(-.5, 101), minor=True)
        ax.set_yticks(np.arange(-.5, 36), minor=True)
        ax.grid(which="minor", color=background, linewidth=.57)
        ax.tick_params(which="both", bottom=False, left=False, labelbottom=False, labelleft=False)
        for side in ax.spines.values():
            side.set_visible(False)
        _, false_hits, missed, found = np.bincount(codes, minlength=4)
        label(x, .292, f"{found} of 558 primes matched", 15, green, True)
        label(x, .231, f"{missed} primes missed", 12, blue)
        label(x+.208, .231, f"{false_hits} composite matches", 12, gold)
    fig.add_artist(Rectangle((.045,.162), .91, .0013, facecolor=slate, transform=fig.transFigure))
    label(.045, .110, "A match means three base-3 digits agree with the prime condition. The grid supplies the verified labels.", 13, muted)
    label(.045, .059, "Each row reads left to right. The two halves of the original grid repeat the same numbers, so each appears once.", 12, muted)
    fig.savefig(output, dpi=180, facecolor=background)
    plt.close(fig)
    print(output)


if __name__ == "__main__":
    rows, near = scaled(diagonal())
    draw(rows, near)
