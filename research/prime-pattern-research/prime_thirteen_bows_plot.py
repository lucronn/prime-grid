"""Plot the original center line and two disjoint prime columns with equal means."""
from itertools import islice
from pathlib import Path

from prime_thirteen_bows import table
from prime_thirteen_bows_compare import layouts
from prime_thirteen_figure import BASE, BLUE, DARK, GOLD, INK, MUTED, TEAL, plt


def main():
    choices = layouts()
    first = table(next(choices))
    other = table(next(islice(choices,9137,None)))
    values = [[row[5] for row in board] for board in (first,other)]
    assert set(values[0]).isdisjoint(values[1])
    assert sum(values[0])==sum(values[1])==13*15110437
    rows = range(1,14)
    fig = plt.figure(figsize=(17,10),facecolor=DARK)

    def text(x,y,value,size=13,color=INK,weight="normal",**style):
        fig.text(x,y,value,fontsize=size,color=color,weight=weight,va="center",**style)

    text(.042,.938,"Thirteen different primes, the same prime average",28,weight="bold")
    text(.043,.878,"Both tables keep the original 13 primes down the middle. Each row, column and long diagonal has a prime average.",15,MUTED)
    text(.066,.791,"Distance from the center prime in each row",17,weight="bold")
    text(.066,.746,"Original line",13,BLUE,"bold")
    text(.191,.746,"Table 1",13,TEAL,"bold")
    text(.29,.746,"Table 9,139",13,GOLD,"bold")
    text(.70,.791,"Column 6",17,weight="bold")
    text(.70,.746,"Table 1",13,TEAL,"bold")
    text(.855,.746,"Table 9,139",13,GOLD,"bold")
    ax = fig.add_axes([.066,.19,.577,.53],facecolor=DARK,xlim=(-6030,6030),ylim=(13.5,.5))
    ax.set_yticks(rows)
    ticks = range(-5400,5401,1800)
    ax.set_xticks(ticks, [f"{n:+,}" if n else "0" for n in ticks])
    ax.tick_params(axis="both",labelsize=12,length=0,pad=9,colors=MUTED)
    for edge in ax.spines.values():
        edge.set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(color=BASE,linewidth=.8)
    for board,color,shape in ((first,TEAL,"o"),(other,GOLD,"D")):
        for j in (5,7):
            displacements = [row[j]-row[6] for row in board]
            assert sum(displacements)==(j-6)*43758
            ax.plot(displacements,rows,marker=shape,color=color,markersize=7.8,markeredgecolor=DARK,
                    markeredgewidth=.95,linewidth=2.1)
    ax.plot([0]*13,rows,marker="s",color=BLUE,markersize=7,markeredgecolor=DARK,linewidth=1.5)
    for i in rows:
        y = .72-.53*(i-.5)/13
        for x,series,color in ((.70,values[0],TEAL),(.855,values[1],GOLD)):
            text(x,y,f"{series[i-1]:,}",15,color,family="monospace")
    text(.066,.093,"The two closest columns mirror each other around the original line.",14,weight="bold")
    text(.066,.05,"Column 6 averages 15,110,437. Column 8 averages 15,117,169.",14,MUTED)
    text(.70,.116,"Both sums",12,MUTED)
    text(.70,.08,"196,435,681 ÷ 13",16,weight="bold")
    text(.70,.041,"= 15,110,437",16,weight="bold")
    fig.savefig(Path(__file__).with_name("prime_thirteen_bows.png"),dpi=220,facecolor=DARK)


if __name__ == "__main__":
    main()
