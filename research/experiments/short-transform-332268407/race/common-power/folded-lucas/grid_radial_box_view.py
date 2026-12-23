"""Magnify the eight pairs on the grid and the eight new primes outside it."""
from flint import ctx, fmpz
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Rectangle
import numpy as np

from grid_proth_patterns import AMBER, BG, DARK, GREEN, MUTED, PURPLE, TEAL, WHITE
from grid_radial_box_transfer import LIFT, STRIDES
from grid_record_pixels import GRID, LAST, WIDTH, viewer_rows
from grid_record_ternary_view import with_grid_fonts

OUTPUT = GRID.with_name("Sixteen primes by factor steps.png")
COLS, ROWS = 17, 9
SCALES = (1, 71, LIFT)


def windows():
    """Respect the reflection across 1 in the center row and the opposite half."""
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    mapping = source[source.index("function numberAt("):source.index("function changeInNumber(")]
    data = viewer_rows(f"""
        const W={WIDTH}, C=(W-1)/2, both=true, radius={COLS//2};
        {mapping}
        for(const scale of [1,71]) for(const a of {list(STRIDES)}) {{
            const offset=last-1-scale*a;
            const x=offset%W, y=Math.floor(offset/W);
            if(x<radius || x>=W-radius) throw Error("Window crosses a row edge");
            for(let j=-{ROWS//2};j<={ROWS//2};j++) {{
                const left=numberAt(x-radius,y+j), right=numberAt(x+radius,y+j);
                if(Math.abs(left-right)!==2*radius) throw Error("Window crosses 1");
                const flags=primeProgression(Math.max(left,right),2*radius+1,1);
                process.stdout.write(left>right?flags:flags.reverse());
            }}
        }}
    """)
    pixels = np.zeros((3, len(STRIDES), ROWS, COLS), dtype=np.uint8)
    for i, scale in enumerate(SCALES):
        for j, a in enumerate(STRIDES):
            for y in range(ROWS):
                for x in range(COLS):
                    delta = (ROWS//2-y)*WIDTH+COLS//2-x
                    pixels[i, j, y, x] = fmpz(1+abs(a*scale+delta)).is_prime()
    assert pixels[:2].tobytes() == data
    matches = (pixels.sum(axis=0) == 3)
    assert matches[:, ROWS//2, COLS//2].all()
    assert np.bincount(matches.sum(axis=0).ravel().astype(int)).tolist() == [146, 6, 0, 0, 0, 0, 0, 0, 1]
    return pixels


def draw(fonts):
    pixels = windows()
    fig = plt.figure(figsize=(18.8, 10.6), facecolor=BG)
    ax = fig.add_axes((0, 0, 1, 1), xlim=(0, 1880), ylim=(1060, 0), aspect="equal")
    ax.set_axis_off()

    def label(x, y, message, size=14, color=WHITE, bold=False, align="left"):
        ax.text(x, y, message, fontsize=size, color=color, fontproperties=fonts[int(bold)],
                ha=align, va="center")

    def rect(x, y, w, h, color):
        ax.add_patch(Rectangle((x, y), w, h, color=color, linewidth=0))

    def mosaic(left, top, values, palette):
        pitch = 11
        cell = np.ones((12, 12), np.uint8)
        cell[:, -1] = cell[-1, :] = 0
        ax.imshow(np.kron(values+1, cell), extent=(left, left+pitch*COLS, top+pitch*ROWS, top),
                  cmap=ListedColormap([BG, DARK, *palette]), vmin=0, vmax=len(palette)+1,
                  interpolation="nearest", aspect="equal")
        ax.add_patch(Rectangle((left+8*pitch-2, top+4*pitch-2), 14, 14,
                               fill=False, lw=1.05, edgecolor=palette[-1]))

    label(52, 61, "Sixteen primes from four factors", 31, WHITE, True)
    label(54, 118, "Start at 31. Multiply its distance from 1 by any combination of 2, 11, 67 and 71. Every result is prime.", 16, MUTED)
    rect(54, 158, 1772, 1, "#30445a")
    label(54, 199, "Factor", 13, MUTED, True)
    tops = (290, 472, 669)
    for i, (tag, detail, color) in enumerate((("Start", "On the grid", TEAL),
                                            ("× 71", "On the grid", PURPLE),
                                            ("× 46,751,251", "Beyond the grid", AMBER))):
        label(53, tops[i]+30, tag, 15, color, True)
        label(53, tops[i]+64, detail, 12, MUTED)
    rect(54, 602, 1772, 1, "#30445a")
    label(53, 856, "All three", 15, GREEN, True)
    label(53, 890, "Aligned pixels", 12, MUTED)
    for j, a in enumerate(STRIDES):
        left = 213+j*204
        center = left+93
        text = " × ".join(str(p) for p in (2, 11, 67) if a//30 % p == 0)
        label(center, 199, text or "1", 14, WHITE, True, "center")
        for i, color in enumerate((TEAL, PURPLE, AMBER)):
            label(center, tops[i]-32, f"{1+a*SCALES[i]:,}", 13, WHITE, True, "center")
            mosaic(left, tops[i], pixels[i, j], [color])
        mosaic(left, 824, pixels[:, j].sum(axis=0), ["#36516b", "#7791af", GREEN])
    rect(54, 957, 1772, 1, "#30445a")
    label(53, 1006, "Only the center matches across all eight columns. Each window spans 17 × 9 pixels.", 14, MUTED)
    for x, hue, legend in ((1250, "#36516b", "One prime"), (1448, "#7791af", "Two"), (1589, GREEN, "Three primes")):
        rect(x, 997, 18, 18, hue)
        label(x+30, 1006, legend, 13)
    fig.savefig(OUTPUT, dpi=220, facecolor=BG)
    plt.close(fig)
    print(OUTPUT)


if __name__ == "__main__":
    ctx.threads = 1
    with_grid_fonts(draw)
