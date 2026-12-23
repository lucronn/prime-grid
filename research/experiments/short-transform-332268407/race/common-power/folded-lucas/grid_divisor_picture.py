"""Plot a viewer pixel and the four longest verified divisor runs."""
from base64 import b64decode
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from flint import fmpz
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.font_manager import FontProperties
from matplotlib.patches import Circle, Rectangle
import numpy as np

from grid_divisor_runs import LAST, LIMIT, WIDTH, read_table, viewer_sieve
from grid_proth_patterns import BG, DARK, GREEN, MUTED, PURPLE, TEAL, WHITE, GRID

OUTPUT = GRID.with_name("Fourfold spacing in Prime Grid.png")
PRIMES = [50342597, 50346137, 50351149, 50348273]
X, Y = 25, 10


def crop(p):
    data = viewer_sieve(LAST, f"""
    for (let x = -{X}; x <= {X}; x++) {{
        process.stdout.write(primeProgression({p+WIDTH*Y}-x, {2*Y+1}, {WIDTH}));
    }}
    """)
    pixels = np.frombuffer(data, np.uint8).reshape(2*X+1, 2*Y+1).T.copy()
    for y, x in np.ndindex(pixels.shape):
        value = p - (x-X) - WIDTH*(y-Y)
        assert pixels[y, x] == fmpz(value).is_prime()
    assert pixels[Y, X]
    pixels[Y, X] = 2
    return pixels


def examples():
    q, u = read_table()
    runs = np.zeros((4, 32), dtype=np.uint8)
    labels = np.zeros((4, 32), dtype=np.int64)
    for row, p in enumerate(PRIMES):
        i = q.searchsorted(p)
        assert q[i] == p
        for t in range(32):
            a = p - (int(u[i]) << (2*t)) % p
            if a <= LIMIT and a % 6 == 5:
                runs[row, t] = 1
                labels[row, t] = a//6
        starts = np.flatnonzero(np.convolve(runs[row], np.ones(6), mode="valid") == 6)
        assert len(starts) == 1
        runs[row, starts[0]:starts[0]+6] = 2
    return runs, labels


def draw(fonts):
    pixels = crop(PRIMES[0])
    runs, labels = examples()
    fig = plt.figure(figsize=(16, 10), facecolor=BG)
    def label(x, y, text, size=13, color=WHITE, bold=False, align="left"):
        fig.text(x, y, text, color=color, va="center", ha=align,
                 fontproperties=fonts[int(bold)], fontsize=size)

    def box(x, y, width, height, color):
        fig.add_artist(Rectangle((x, y), width, height, color=color, lw=0,
                                 transform=fig.transFigure))

    label(.047, .937, "One grid prime divides six candidates in a row", 27, bold=True)
    label(.047, .883, "Each layer multiplies the power of two by 4. Along a run, the distance between successive candidate labels also quadruples.", 14, MUTED)
    label(.047, .801, "Grid prime  50,342,597", 17, GREEN, True)
    row, col = divmod(LAST-PRIMES[0], WIDTH)
    label(.597, .798, f"Column {col:,}   /   Row {row:,}", 12, MUTED, align="right")
    height = .55*1.6*pixels.shape[0]/pixels.shape[1]
    ax = fig.add_axes([.047, .405, .55, height])
    ax.imshow(pixels, cmap=ListedColormap([DARK, TEAL, GREEN]), interpolation="nearest")
    ax.set_xticks(np.arange(-.5, 2*X+1), minor=True)
    ax.set_yticks(np.arange(-.5, 2*Y+1), minor=True)
    ax.grid(which="minor", color=BG, linewidth=.65)
    ax.tick_params(which="both", bottom=False, left=False, labelbottom=False, labelleft=False)
    for side in ax.spines.values():
        side.set_visible(False)
    for a, b in ((-.5, X-1.85), (X+1.85, 2*X+.5)):
        ax.plot([a, b], [Y, Y], color=PURPLE, lw=1.4)
    for a, b in ((-.5, Y-1.85), (Y+1.85, 2*Y+.5)):
        ax.plot([X, X], [a, b], color=PURPLE, lw=1.4)
    ax.add_patch(Circle((X, Y), 1.5, fill=False, linewidth=1.7, edgecolor=WHITE))
    label(.641, .801, "Six verified divisions", 17, bold=True)
    for x, word in zip((.681, .831, .954), ("Layer", "Candidate label", "Gap")):
        label(x, .739, word, 12, MUTED, align="right")
    box(.641, .714, .313, .0014, "#344761")
    for i, t in enumerate(np.flatnonzero(runs[0] == 2)):
        y = .680-.049*i
        gap = "—" if not i else f"{labels[0,t-1]-labels[0,t]:,}"
        label(.681, y, str(t), 14, align="right")
        label(.831, y, f"{labels[0,t]:,}", 14, align="right")
        label(.954, y, gap, 14, GREEN if i else MUTED, True, "right")
    label(.047, .332, "All four longest runs across 32 layers", 17, bold=True)
    for x, color, word in ((.616, GREEN, "Six-layer run"), (.773, TEAL, "Other divisor match")):
        box(x, .324, .011, .017, color)
        label(x+.018, .333, word, 12)
    step = .785/32
    for t in range(32):
        label(.169+(t+.5)*step, .272, str(t), 10, MUTED, align="center")
    for i, p in enumerate(PRIMES):
        y = .233 - i*.037
        label(.047, y, f"{p:,}", 13, GREEN if not i else WHITE, not i)
        for t in range(32):
            box(.169+t*step+.001, y-.0155, step-.002, .031,
                (DARK, TEAL, GREEN)[runs[i,t]])
    label(.047, .053, "The full scan checked 937,994 grid primes. Six is the longest possible run for these candidates across layers 0–31.", 13, MUTED)
    fig.savefig(OUTPUT, facecolor=BG, dpi=200)
    plt.close(fig)
    print(OUTPUT)


if __name__ == "__main__":
    html = GRID.with_name("Explore Prime Grid.html").read_text()
    with TemporaryDirectory() as folder:
        fonts = []
        for weight in (400, 600):
            path = Path(folder) / f"Inter-{weight}.ttf"
            pattern = rf"font-family:Inter;font-weight:{weight};src:url\(data:font/ttf;base64,([A-Za-z0-9+/=]+)"
            path.write_bytes(b64decode(re.search(pattern, html).group(1)))
            fonts.append(FontProperties(fname=path))
        draw(fonts)
