"""Show the 573 matched pixels by multiplier and the separate 256-window control."""
from math import gcd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np
from flint import ctx, fmpz

from grid_proth_patterns import BG, GREEN, MUTED, TEAL, WHITE
from grid_radial_crowd import GRID, LAST, SEED, visible
from grid_radial_seed import LOW, holdout, progressions
from grid_record_ternary_view import with_grid_fonts

OUTPUT = GRID.with_name("573 double matches.png")


def draw(fonts):
    roots = [p for p in visible(SEED) if 813 <= p < 1024]
    lines = list(progressions(roots,LOW,LAST))
    last_column = max((v[-1]-1)//v.step for _,_,v in lines)
    cells = np.zeros((len(lines),last_column+1),np.uint8)
    for i,(_,_,positions) in enumerate(lines):
        for n in positions:
            j = (n-1)//positions.step
            cells[i,j] = 1 if gcd(n,231)>1 else 2
            if fmpz(n).is_prime():
                cells[i,j] = 3
    totals = (cells==3).sum(axis=0)
    assert totals.sum() == 573 and totals.argmax() == 231 and totals[231] == 11
    assert (cells[:,231] >= 2).all()
    raw,subset = holdout(roots,(859,919),231)
    fig = plt.figure(figsize=(18,13.2),facecolor=BG)
    ax = fig.add_axes((0,0,1,1),xlim=(0,1800),ylim=(1320,0))
    ax.set_axis_off()

    def text(x,y,message,size=13,color=WHITE,bold=False,align="left"):
        ax.text(x,y,message,fontsize=size,color=color,va="center",ha=align,
                fontproperties=fonts[int(bold)])

    def box(x,y,w,h,color):
        ax.add_patch(Rectangle((x,y),w,h,facecolor=color,linewidth=0))

    text(54,56,"573 primes where two grid steps meet",30,WHITE,True)
    text(55,110,"Each row pairs r and s. Column j shows the number 1 + 2 × r × s × j, from 268,435,456 to 536,838,145.",16,MUTED)
    colors = (BG,"#15283d","#395471",TEAL,GREEN)
    for x,color,label in [(56,TEAL,"Prime"),(234,GREEN,"Prime at j = 231"),
                          (555,colors[2],"Other composite"),(870,colors[1],"Divisible by 3, 7 or 11")]:
        box(x,151,18,18,color)
        text(x+30,160,label,13)
    text(1745,160,"Blank cells fall outside the grid interval.",12,MUTED,align="right")
    left,top,pitch = 214,346,1440/(last_column-129)
    text(56,240,"Primes",12,MUTED)
    text(56,262,"per column",12,MUTED)
    text(56,316,"r × s",13,MUTED,True)
    text(1744,316,"Hits",13,MUTED,True,"right")
    for j in range(130,last_column+1):
        x = left+(j-130)*pitch
        color = GREEN if j==231 else TEAL
        box(x,292-7*totals[j],pitch-1,7*totals[j],color)
        if j%20==0 or j==231:
            text(x+3,316,str(j),12,GREEN if j==231 else MUTED,j==231,"center")
        if j==231:
            text(x+16,215,"11 primes",13,GREEN,True)
            box(x-1,top-4,pitch+1,36*20+4,"#678b32")
        for i,code in enumerate(cells[:,j]):
            if code:
                box(x,top+i*20,pitch-1,17,colors[4 if code==3 and j==231 else code])
    assert not cells[:,:130].any()
    for i,(r,s,_) in enumerate(lines):
        y = top+i*20+8
        best = (r,s) == (859,919)
        color = GREEN if best else MUTED
        text(55,y,f"{r} × {s}",11,color,best)
        text(1744,y,str(int(np.count_nonzero(cells[i]==3))),11,color,best,"right")
    box(56,1091,1688,1,"#405372")
    text(56,1134,"Does the peak at 231 repeat?",20,WHITE,True)
    text(56,1182,"Across 1,401,144 fresh positions, whenever 231 divided j,",14,MUTED)
    text(56,1215,"the number had remainder 1 on division by 3, 7 and 11.",14,MUTED)
    text(56,1265,"Removing those composites directly kept all 117,305 primes.",14,TEAL,True)
    for i,(label,a,b) in enumerate([("Every position",raw[-1],raw[0]),
                                  ("j divisible by 231",subset[-1],subset[0]),
                                  ("Exclude multiples of 3, 7 or 11",raw[-1],raw[1])]):
        y = 1142+i*56
        color = [MUTED,GREEN,TEAL][i]
        text(880,y,label,13)
        box(1240,y-10,400,20,"#15283d")
        box(1240,y-10,2350*a/b,20,color)
        text(1745,y,f"{a/b:.2%}",13,color,True,"right")
    fig.savefig(OUTPUT,dpi=200,facecolor=BG)
    plt.close(fig)
    print(OUTPUT)


if __name__ == "__main__":
    ctx.threads = 1
    with_grid_fonts(draw)
