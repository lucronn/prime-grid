"""Display all 1,152 factor positions and the matches under a half turn."""
from flint import ctx
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

from grid_proth_patterns import BG, DARK, GREEN, MUTED, TEAL, WHITE
from grid_radial_crowd import SEED, GRID, divisors, pairs, visible
from grid_record_ternary_view import with_grid_fonts

OUTPUT = GRID.with_name("47 prime pairs in one span.png")


def draw(fonts):
    primes = visible(SEED)
    matches = pairs(SEED, primes)
    paired = {n for row in matches for n in row}
    rows, columns = divisors(864), divisors(425425)
    labels = {1+a*b for a in rows for b in columns}
    assert labels == {1+d for d in divisors(SEED)}
    assert len(paired) == 94 and len(primes) == 351
    assert (307, 1_201_201) in matches

    fig = plt.figure(figsize=(17, 10.1), facecolor=BG)
    ax = fig.add_axes((0, 0, 1, 1), xlim=(0,1700), ylim=(1010,0))
    ax.set_axis_off()

    def text(x, y, value, size=14, color=WHITE, bold=False, align="left", rotation=0):
        ax.text(x, y, value, va="center", ha=align, fontproperties=fonts[int(bold)],
                color=color, fontsize=size, rotation=rotation, rotation_mode="anchor")

    def block(x, y, w, h, color):
        ax.add_patch(Rectangle((x,y), w,h, facecolor=color, linewidth=0))

    text(54,57,"351 primes share one span",32,WHITE,True)
    text(56,111,"Multiply a row by a column and add 1. Each product divides 367,567,200.",16,MUTED)
    block(56,150,1588,1,"#334861")
    left, top, pitch = 105, 267, 25
    for i,a in enumerate(rows):
        y = top+pitch*i
        text(left-15,y+11,f"{a:,}",11,MUTED,align="right")
        for j,b in enumerate(columns):
            x = left+pitch*j
            if i == 0:
                text(x+11,top-12,f"{b:,}",10.5,MUTED,rotation=65)
            n = 1+a*b
            opposite = 1+rows[-i-1]*columns[-j-1]
            assert (n-1)*(opposite-1) == SEED
            assert (n in paired) == (n in primes and opposite in primes)
            color = GREEN if n in paired else TEAL if n in primes else DARK
            block(x,y,pitch-3,pitch-3,color)
            if n in (307, 1_201_201):
                block(x+5,y+5,12,12,BG)
                block(x+8,y+8,6,6,WHITE)
    x = 1352
    text(x,279,"47 matched pairs",20,GREEN,True)
    text(x,325,"Turn the grid 180°.",14)
    text(x,356,"Green lands on green.",14)
    for i,(color,label) in enumerate(((GREEN,"94 paired primes"),(TEAL,"257 other primes"),
                                      (DARK,"801 composites"))):
        y = 420+i*42
        block(x,y-9,19,19,color)
        text(x+33,y,label,14,MUTED)
    block(x,564,285,1,"#334861")
    text(x,614,"Marked pair",16,WHITE,True)
    for i,label in enumerate(("18 × 17 + 1", "48 × 25,025 + 1")):
        y = 664+110*i
        text(x,y,label,14,MUTED)
        text(x,y+38,("307","1,201,201")[i],22,GREEN,True)
    block(56,904,1588,1,"#334861")
    text(56,955,"Every green pair follows the same rule",15,WHITE,True)
    text(590,955,"(307 − 1) × (1,201,201 − 1) = 367,567,200",16,GREEN,True)
    text(1644,955,"Prime Grid",13,MUTED,align="right")
    fig.savefig(OUTPUT, dpi=220, facecolor=BG)
    plt.close(fig)
    print(OUTPUT)


if __name__ == "__main__":
    ctx.threads = 1
    with_grid_fonts(draw)
