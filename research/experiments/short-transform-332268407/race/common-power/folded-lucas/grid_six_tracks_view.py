"""Magnify the six actual Prime Grid neighborhoods and show the two out-of-sample tests."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from flint import ctx, fmpz
import numpy as np

from grid_proth_patterns import BG, DARK, GREEN, MUTED, TEAL, WHITE
from grid_record_ternary_view import with_grid_fonts
from grid_six_tracks import GRID, LAST, WIDTH, labels, viewer, viewer_rows

OUTPUT = GRID.with_name("Six primes on one row.png")
SIDE = 19
MID = SIDE//2
Y = 4303


def neighborhoods():
    marks = viewer()
    j = int(np.flatnonzero(marks.all(axis=0))[0])+1
    numbers = sorted(labels(j),reverse=True)
    points = [divmod(LAST-n,WIDTH) for n in numbers]
    assert all(y==Y for y,x in points)
    program = f"""
    for (const n of {numbers!r}) {{
        for(let dy=-{MID};dy<={MID};dy++) {{
            process.stdout.write(primeProgression(n-dy*{WIDTH}+{MID},{SIDE},1));
        }}
    }}
    """
    values = np.frombuffer(viewer_rows(program),np.uint8).reshape(6,SIDE,SIDE)
    for i,n in enumerate(numbers):
        assert values[i,MID,MID]
        for y,x in np.ndindex(SIDE,SIDE):
            assert values[i,y,x]==fmpz(n-WIDTH*(y-MID)-(x-MID)).is_prime()
    return numbers,points,values


def draw(fonts):
    numbers,points,pixels = neighborhoods()
    fig = plt.figure(figsize=(18,11.4),facecolor=BG)
    ax = fig.add_axes((0,0,1,1),xlim=(0,1800),ylim=(1140,0))
    ax.set_axis_off()

    def text(x,y,label,size=13,color=WHITE,weight=0,align="left"):
        ax.text(x,y,label,fontsize=size,color=color,va="center",ha=align,fontproperties=fonts[weight])

    def box(x,y,w,h,color):
        ax.add_patch(Rectangle((x,y),w,h,facecolor=color,linewidth=0))

    def line(xs,ys,color,thick=1):
        ax.plot(xs,ys,color=color,linewidth=thick,solid_capstyle="round")

    text(62,59,"Six primes on one row",31,WHITE,1)
    text(62,115,"At 12,080 steps above the center, each diagonal lands on the middle of three evenly spaced primes. Only one of 14,073 rows matched.",15,MUTED)
    for x,color,label in [(1185,GREEN,"Matched prime"),(1415,TEAL,"Other prime"),(1613,"#34516c","Composite")]:
        box(x,50,17,17,color)
        text(x+29,59,label,12)
    left,right = 62,1738
    text(left,179,"Upper grid   /   y = 4,303",13,WHITE,1)
    text(900,179,"x = 16,383",12,MUTED,align="center")
    text(right,179,"Zero-based pixel coordinates",12,MUTED,align="right")
    line([left,right],[212,212],"#4a667f",1.5)
    for x in (left,900,right):
        line([x,x],[204,220],MUTED)
    centers = [186,459,732,1068,1341,1614]
    for i,(_,x) in enumerate(points):
        real = left+(right-left)*x/(WIDTH-1)
        xc = centers[i]
        line([real,real,xc,xc],[216,233,302,312],"#446482",1.2)
        box(real-4,204,8,16,GREEN)
    for i,(n,(_,x),xc) in enumerate(zip(numbers,points,centers,strict=True)):
        text(xc,337,f"x = {x:,}",14,WHITE,1,"center")
        corner = xc-9.5*13
        for y0,x0 in np.ndindex(SIDE,SIDE):
            active = (y0,x0)==(MID,MID)
            color = GREEN if active else TEAL if pixels[i,y0,x0] else DARK
            box(corner+13*x0,365+13*y0,11.4,11.4,color)
        for dx,dy in [(0,-1),(0,1),(-1,0),(1,0)]:
            box(xc+dx*134-2,488+dy*134-2,4,4,GREEN)
        text(xc,650,f"{n:,}",16,GREEN,1,"center")
    for i,gap in [(0,630),(3,2310)]:
        for l,r in [(centers[i],centers[i+1]),(centers[i+1],centers[i+2])]:
            mid = (l+r)/2
            line([l,l,mid-66],[682,696,696],"#7292ad",1)
            line([r,r,mid+66],[682,696,696],"#7292ad",1)
            text((l+r)/2,696,f"{gap:,} pixels",12,MUTED,align="center")
    text(459,751,"Each diagonal step adds 32,768",15,WHITE,1,"center")
    text(1341,751,"Each diagonal step adds 32,766",15,WHITE,1,"center")
    box(left,798,right-left,1.5,"#364d65")
    text(left,850,"Finding all six",20,WHITE,1)
    text(left,906,"Screening all six positions together through 251",15)
    text(left,944,"left 8,504 of 4,194,304 new rows to test.",15)
    text(left,1015,"All 39 six-prime rows survived.",18,GREEN,1)
    text(840,850,"Can five primes predict the sixth?",20,WHITE,1)
    text(840,901,"Next 125,829,120 rows, after checking the target through 251",14,MUTED)
    for y,label,n,d,color in [(957,"All eligible targets",8900799,25254443,TEAL),
                              (1015,"Five prime neighbors",473,1358,GREEN)]:
        text(840,y,label,14)
        box(1172,y-10,423,21,DARK)
        box(1172,y-10,423*n/d/.5,21,color)
        text(1738,y,f"{n/d:.2%}",16,color,1,"right")
    text(840,1081,"The target is the middle pixel of the left group.",13,MUTED)
    fig.savefig(OUTPUT,dpi=200,facecolor=BG)
    plt.close(fig)
    print(OUTPUT)


if __name__=="__main__":
    ctx.threads = 1
    with_grid_fonts(draw)
