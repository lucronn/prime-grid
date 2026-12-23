"""Recreate a shifted pair just beyond Prime Grid's top row."""
from base64 import b64decode
from pathlib import Path
import re
from subprocess import run
from tempfile import TemporaryDirectory

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.font_manager import FontProperties
from matplotlib.patches import Circle, Rectangle
import numpy as np
from flint import fmpz

from grid_proth_diagonal import refined_mask
from grid_proth_rising import GAP, LAST, STEP, offset, remaining_mask
from mersenne_grid_selection import GRID, WIDTH
from proth_interval_nodes import interval

VIEWER = GRID.with_name("Explore Prime Grid.html")
OUTPUT = GRID.with_name("Prime factor overlap.png")
Q = 536_862_419
LABELS = (831_482, 5_291_308)
X, Y = 40, 20


def viewer_grid(html):
    """Run the actual viewer's base sieve and diagonal evaluator with an extended limit."""
    def section(start, end):
        a = html.index(start)
        return html[a:html.index(end, a)]

    # The central pixel is on the first new row. Reassemble rising diagonals.
    high = Q + GAP + Y*WIDTH + X
    program = f"const last={high};\n" + section("const small = [];", "function at(n")
    program += section("const inverseByStride=", "function primeLine(")
    program += f"""
    for (const q of [{Q},{Q+GAP}]) {{
      for (let x = -{X+Y}; x <= {X+Y}; x++) {{
        const line = primeProgression(q+{Y}*{STEP}-x, {2*Y+1}, {STEP});
        process.stdout.write(line);
      }}
    }}
    """
    data = run(["rtk", "proxy", "node", "-"], input=program.encode(),
               capture_output=True, check=True).stdout
    lines = np.frombuffer(data, dtype=np.uint8).reshape(2, 2*(X+Y)+1, 2*Y+1)
    row, col = np.indices((2*Y+1, 2*X+1))
    panels = lines[:, col+row, row]
    for i in range(2):
        values = Q+i*GAP+(Y-row)*WIDTH+X-col
        check = [bool(fmpz(n).is_prime()) for n in values.reshape(-1).tolist()]
        assert np.array_equal(panels[i].ravel(), check)
    return panels[0]+2*panels[1]


def verify():
    earlier, current = refined_mask(), remaining_mask()
    y = interval()[1]
    for j, q in zip(LABELS, (Q, Q+GAP)):
        assert earlier[j] and not current[j] and LAST < q <= LAST+WIDTH
        assert y % offset(j) == 0 and (1+y//offset(j)) % q == 0
        print("Verified", q, "divides candidate", j)


def draw(data, fonts):
    bg, text, dim = "#07111e", "#f5f8ff", "#adc0d7"
    colors = ["#17283b", "#44e8d0", "#ffb754", "#b6ff00"]
    fig = plt.figure(figsize=(15.4, 8.4), facecolor=bg)
    def label(x, y, value, size, color=text, bold=False):
        fig.text(x, y, value, fontsize=size, color=color, va="center",
                 fontproperties=fonts[int(bold)])

    label(.045, .926, "Two prime factors, 2,310 pixels apart", 27, bold=True)
    label(.045, .852, "The circled pixel sits one row above the original grid. Its two primes divide different 100-million-digit candidates.", 13, dim)
    for i, (x, word) in enumerate(zip([.046, .210, .373], ["Source only", "Copy only", "Both prime"])):
        fig.add_artist(Rectangle((x, .772), .012, .022, color=colors[i+1], transform=fig.transFigure))
        label(x+.019, .783, word, 12)
    label(.536, .783, f"{np.count_nonzero(data == 3)} overlaps in this view", 12, dim)
    ax = fig.add_axes([.045, .157, .618, .575])
    ax.imshow(data, cmap=ListedColormap(colors), interpolation="nearest", vmin=0, vmax=3)
    ax.set_xticks(np.arange(-.5, 2*X+1), minor=True)
    ax.set_yticks(np.arange(-.5, 2*Y+1), minor=True)
    ax.grid(which="minor", color=bg, linewidth=.65)
    ax.tick_params(which="both", bottom=False, left=False, labelbottom=False, labelleft=False)
    for side in ax.spines.values():
        side.set_visible(False)
    for a, b in ((-.5, X-2.2), (X+2.2, 2*X+.5)):
        ax.plot([a, b], [Y, Y], color="#b794ff", lw=1.15)
    for a, b in ((-.5, Y-2.2), (Y+2.2, 2*Y+.5)):
        ax.plot([X, X], [a, b], color="#b794ff", lw=1.15)
    ax.add_patch(Circle((X, Y), 1.85, fill=False, linewidth=2.1, edgecolor="white"))
    label(.045, .109, "Reading left adds 1. Moving up and right adds 32,766.", 12, dim)
    label(.698, .688, "At the crosshairs", 17, bold=True)
    for i, (q, j) in enumerate(zip((Q, Q+GAP), LABELS)):
        level = .590-.151*i
        label(.698, level, f"{q:,}", 21, colors[i+1], True)
        label(.698, level-.059, f"Divides candidate {j:,}", 13)
    fig.add_artist(Rectangle((.698, .306), .257, .0018, color="#344761", transform=fig.transFigure))
    label(.698, .245, "Across the extended grid", 14, bold=True)
    label(.698, .189, "476 pairs had two useful divisors.", 12)
    label(.698, .140, "About 495 were expected by chance", 11.5, dim)
    label(.698, .101, "at the local rate of divisor matches.", 11.5, dim)
    fig.savefig(OUTPUT, dpi=180, facecolor=bg)
    plt.close(fig)
    print("Viewer counts", np.bincount(data.ravel()).tolist(), OUTPUT)


if __name__ == "__main__":
    html = VIEWER.read_text()
    data = viewer_grid(html)
    assert data[Y, X] == 3
    verify()
    with TemporaryDirectory() as folder:
        fonts = []
        for weight in (400, 600):
            path = Path(folder)/f"Inter-{weight}.ttf"
            pattern = rf"font-family:Inter;font-weight:{weight};src:url\(data:font/ttf;base64,([A-Za-z0-9+/=]+)"
            path.write_bytes(b64decode(re.search(pattern, html).group(1)))
            fonts.append(FontProperties(fname=path))
        draw(data, fonts)
