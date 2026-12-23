"""Display the exact response columns and an adaptive split at the prize exponent."""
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
import numpy as np

from grid_proth_patterns import BG, DARK, GREEN, GRID, MUTED, PURPLE, TEAL, WHITE
from grid_scalar_double import FOLLOW, PAIR, PAIR_STAGE, POWER, STEP, compile_native, index, mixing

OUTPUT = GRID.with_name("Repeating gaps in Prime Grid.png")
START = 6_979_200
ROSE = "#ff8e7d"
GAP = "#66528c"


def responses(folder):
    exe = compile_native(folder, "grid_scalar_wave")
    stream = run(["rtk", "proxy", exe, str(1 << 25), str(POWER)],
                 check=True, capture_output=True).stdout
    data = np.frombuffer(stream, np.uint8)

    def row(p, j, labels):
        d = index(p)+j*STEP-np.asarray(labels, np.int32)
        answer = np.zeros(len(d), np.uint8)
        assert max(d) < 8*len(data)
        for offset in mixing(p, j):
            pos = d-offset*STEP
            keep = pos >= 0
            answer[keep] ^= (data[pos[keep] >> 3] >> (pos[keep] & 7) & 1).astype(np.uint8)
        return answer

    labels = np.arange(START, START+96)
    picture = np.array([row(0, j, labels) for j in range(FOLLOW+1)])
    regular = labels % 16 == 13
    extra = (labels % 256 == 181) | (labels % 1024 == 725)
    assert np.array_equal(~picture.any(axis=0), regular | extra)
    picture[:, regular] = 2
    picture[:, extra] = 3
    assert all(not row(i, 0, PAIR).any() for i in range(PAIR_STAGE))
    assert row(PAIR_STAGE, 0, PAIR).all()
    pair = np.array([row(PAIR_STAGE, j, PAIR) for j in range(1, FOLLOW+1)]).T
    assert np.array_equal(np.flatnonzero(pair[0] ^ pair[1]), [24])
    assert tuple(pair[:, 24]) == (0, 1)
    return picture, pair


def draw(folder):
    picture, pair = responses(folder)
    html = GRID.with_name("Explore Prime Grid.html").read_text()
    fonts = []
    for weight in (400, 600):
        path = Path(folder) / f"Inter-{weight}.ttf"
        pattern = rf"font-family:Inter;font-weight:{weight};src:url\(data:font/ttf;base64,([A-Za-z0-9+/=]+)"
        path.write_bytes(b64decode(re.search(pattern, html).group(1)))
        fonts.append(FontProperties(fname=path))

    fig = plt.figure(figsize=(16, 11), facecolor=BG)

    def text(x, y, label, size=13, color=WHITE, bold=False, align="left"):
        fig.text(x, y, label, ha=align, va="center", color=color,
                 fontsize=size, fontproperties=fonts[int(bold)])

    def matrix(values, x, y, width, colors, lw):
        rows, cols = values.shape
        ax = fig.add_axes([x, y, width, width*rows/cols*16/11])
        ax.imshow(values, cmap=ListedColormap(colors), vmin=0, vmax=len(colors)-1,
                  interpolation="nearest")
        ax.set_xticks(np.arange(-.5, cols))
        ax.set_yticks(np.arange(-.5, rows))
        ax.tick_params(length=0, labelbottom=False, labelleft=False)
        ax.grid(color=BG, lw=lw)
        for spine in ax.spines.values():
            spine.set_visible(False)

    text(.05, .938, "The scan skips 2,222 positions in every band of 32,768", 26, bold=True)
    text(.05, .882, "Each column is a candidate label. Teal shows which answers would change if that label alone produced a two-square hit.", 13.8, MUTED)
    text(.05, .821, "First probe and 26 possible follow-ups", 16.5, bold=True)
    text(.95, .821, f"Labels {START:,} through {START+95:,}", 13, MUTED, align="right")
    matrix(picture, .05, .423, .9, [DARK, TEAL, GAP, PURPLE], .8)
    text(.05, .389, "Purple columns never affect these answers. Six repeat every 16 positions. The two brighter columns repeat every 256 and 1,024.", 13, MUTED)
    text(.05, .309, "One more answer separates two matching patterns", 18, bold=True)
    text(.05, .258, "Both labels first trigger probe 7. Their first 21 follow-ups agree. The decoder jumps to offset 25, which distinguishes the two.", 13.4, MUTED)
    left, width = .195, .695
    pair = pair.copy()
    pair[:, [21, 22, 23, 25]] = 2
    pair[:, 24] = [3, 4]
    matrix(pair, left, .122, width, [DARK, TEAL, BG, ROSE, GREEN], 2)
    for i, label in enumerate(PAIR):
        y = .122+(1.5-i)*width/26*16/11
        text(.05, y, f"{label:,}", 14, WHITE, True)
        text(.912, y, f"Bit {i}", 13.5, [ROSE, GREEN][i], True)
    for offset in (1, 5, 10, 15, 21, 25):
        text(left+(offset-.5)*width/26, .092, str(offset), 11, MUTED, align="center")
    text(.05, .045, "The rows show predicted responses to individual hits. The primality of the two candidates is unknown.", 12.5, MUTED)
    fig.savefig(OUTPUT, facecolor=BG, dpi=200)
    plt.close(fig)
    print(OUTPUT)


if __name__ == "__main__":
    with TemporaryDirectory() as folder:
        draw(folder)
