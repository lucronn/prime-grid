"""Show the five complete reciprocal runs in verified Prime Grid neighborhoods."""
from math import isqrt, lcm

from flint import ctx, fmpz
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np

from grid_proth_patterns import AMBER, BG, DARK, GREEN, MUTED, TEAL, WHITE
from grid_record_ternary_view import with_grid_fonts
from grid_reciprocal_runs import GRID, LAST, SPANS, WIDTH, viewer_rows
from grid_strip_holdout import small_primes


OUTPUT = GRID.with_name("Seven primes by division.png")
STEP = 2*lcm(*range(1, 8))
SIDE = 13
MID = SIDE//2


def neighborhoods():
    """Check both coordinate maps and read each little square from the viewer."""
    assert LAST-1 == 536_838_144 and STEP == 840 and len(SPANS) == 5
    assert all(span % STEP == 0 for span in SPANS)
    numbers = [[1+span//d for d in range(1, 9)] for span in SPANS]
    html = GRID.with_name("Explore Prime Grid.html").read_text()
    mapping = html[html.index("function at(n,"):html.index("function changeInNumber(")]
    raw = viewer_rows(f"""
    const W={WIDTH}, C=(W-1)/2, rowCount=W, both=true, downward=false;
    {mapping}
    const count=Math.floor((last-1)/{STEP}), keep=new Uint8Array(count).fill(1);
    for (let d=1; d<=7; ++d) {{
      const stride={STEP}/d, flags=primeProgression(1+count*stride,count,stride);
      for (let i=0; i<count; ++i) keep[i] &= flags[count-i-1];
    }}
    const winners=[];
    for (let i=0; i<count; ++i) if (keep[i]) winners.push({STEP}*(i+1));
    if (winners.join()!=={SPANS!r}.join()) throw Error("Unexpected seven-prime spans");
    for (const row of {numbers!r}) for (const n of row) {{
      const center=at(n,false);
      for (let dy=-{MID}; dy<={MID}; ++dy) {{
        const x=Math.floor(center.x)-{MID}, y=Math.floor(center.y)+dy;
        if (x<0 || x+{SIDE}>W || y<0 || y>=C) throw Error("Off grid");
        const start=numberAt(x,y);
        for (let j=0; j<{SIDE}; ++j) {{
          if (numberAt(x+j,y)!==start-j || numberAt(W-1-x-j,W-1-y)!==start-j)
            throw Error("Incorrect pixel mapping");
        }}
        process.stdout.write(primeProgression(start,{SIDE},1));
      }}
    }}
    """)
    flags = np.frombuffer(raw, np.uint8).reshape(len(SPANS), 8, SIDE, SIDE)
    for i, j, y, x in np.ndindex(flags.shape):
        n = numbers[i][j] - WIDTH*(y-MID) - (x-MID)
        assert flags[i, j, y, x] == fmpz(n).is_prime()
    assert flags[:, :7, MID, MID].all() and not flags[:, 7, MID, MID].any()
    factors = [next(p for p in small_primes(isqrt(row[7])) if row[7] % p == 0)
               for row in numbers]
    assert factors == [2, 11, 211, 13, 11]
    print("Eligible spans, verified pixels, least factors", (LAST-1)//STEP, flags.size, factors)
    return numbers, flags, factors


def draw(fonts):
    numbers, flags, factors = neighborhoods()
    width, height = 1920, 1510
    fig = plt.figure(figsize=(width/100, height/100), facecolor=BG)
    ax = fig.add_axes((0, 0, 1, 1), xlim=(0, width), ylim=(height, 0))
    ax.set_axis_off()

    def text(x, y, value, size=14, color=WHITE, bold=False, align="left"):
        ax.text(x, y, value, fontsize=size, color=color, ha=align, va="center",
                fontproperties=fonts[int(bold)])

    def box(x, y, w, h, color):
        ax.add_patch(Rectangle((x, y), w, h, color=color, linewidth=0))

    left, right = 60, width-60
    text(left, 59, "Seven primes by division", 32, WHITE, True)
    text(right, 59, "n = 1 + T / d", 25, WHITE, True, "right")
    text(left, 116, f"Only five values of T from 1 to {LAST-1:,} give a prime for every d from 1 through 7. All five runs stop at d = 8.", 16, MUTED)
    for x, color, label in [(left, GREEN, "Prime center"), (275, AMBER, "Composite center"),
                            (542, TEAL, "Nearby prime"), (762, DARK, "Nearby composite")]:
        box(x, 162, 18, 18, color)
        text(x+29, 171, label, 13)
    text(right, 171, f"Each view covers {SIDE} × {SIDE} pixels in the upper half of Prime Grid.", 13, MUTED, align="right")

    centers = [348+198*j for j in range(7)] + [1764]
    box(1647, 212, 234, 1184, "#1c1c22")
    text(left, 241, "Span T", 16, WHITE, True)
    for d, x in enumerate(centers, 1):
        text(x, 241, f"d = {d}", 16, AMBER if d == 8 else WHITE, True, "center")
    box(left, 269, right-left, 2, "#425770")
    pitch = 10
    y_pixels, x_pixels = np.indices((SIDE, SIDE))
    for i, (span, row, factor) in enumerate(zip(SPANS, numbers, factors, strict=True)):
        y = 354 + i*225
        if i:
            box(left, y-84, right-left, 1, "#26394f")
        text(left, y-7, f"{span:,}", 18, WHITE, True)
        text(left, y+32, f"840 × {span//STEP:,}", 14, MUTED)
        for x in centers[:6]:
            box(x+70, y-0.75, 58, 1.5, "#506e2b")
        for j, (x, n) in enumerate(zip(centers, row, strict=True)):
            composite = j == 7
            color = AMBER if composite else GREEN
            colors = np.where(flags[i, j].ravel(), TEAL, DARK)
            ax.scatter(x+(x_pixels-MID)*pitch, y+(y_pixels-MID)*pitch, marker="s",
                       s=(8.5*72/100)**2, c=colors, linewidths=0, zorder=2)
            # Frame the single target cell without covering adjacent observations.
            ax.scatter(x, y, marker="s", s=(12*72/100)**2, c=color,
                       edgecolors=BG, linewidths=0.85, zorder=3)
            for dx, dy in ((-1, 0), (1, 0), (0, -1), (0, 1)):
                box(x+dx*70-1.5, y+dy*70-1.5, 3, 3, color)
            text(x, y+93, f"{n:,}", 14, color, True, "center")
            if composite:
                text(x, y+119, f"{factor:,} × {n//factor:,}", 12.5, MUTED, align="center")

    box(left, 1396, right-left, 2, "#425770")
    text(left, 1448, "All seven quotients T / d must be even, so T must be a multiple of 840.", 15)
    text(right, 1448, f"All {flags.size:,} pixels verified with FLINT", 13, MUTED, align="right")
    fig.savefig(OUTPUT, dpi=200, facecolor=BG)
    plt.close(fig)
    print(OUTPUT)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    with_grid_fonts(draw)
