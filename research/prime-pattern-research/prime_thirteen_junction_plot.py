"""Draw the two rescaled grids with their shared prime positions."""

from contextlib import redirect_stdout
from math import isqrt
from pathlib import Path

import prime_thirteen_compatibility as square
from prime_thirteen_figure import BLUE, DARK, GOLD, INK, MUTED, TEAL, Rectangle, plt
from prime_thirteen_junction import A, B, ANCHORS, CROSS, PIVOT, TERMS, U, V, picture

BASE = "#1b2d46"
RULE = "#364c66"
LILAC = "#bfadff"
PINK = "#ff91be"


def label(fig, x, y, value, size, color=INK, **kwargs):
    fig.text(x, y, value, size=size, color=color, **kwargs)


def pixel(ax, x, y, color, text=None, ink=DARK):
    ax.add_patch(Rectangle((x-.451, y-.451), .902, .902, lw=0, color=color))
    if text:
        ax.text(x, y, text, size=10.5, color=ink, weight="bold", va="center", ha="center")


def panel(fig, left, title, subtitle, marks, accent, overlay=False):
    label(fig, left, .802, title, 18, weight="bold")
    label(fig, left, .770, subtitle, 13.5, MUTED)
    ax = fig.add_axes([left, .340, .28, .418])
    ax.set(xlim=(-1.7, 12.65), ylim=(12.65, -1.65), aspect="equal")
    ax.axis("off")
    for i in TERMS:
        ax.text(i, -1, f"{i+1}", ha="center", va="center",
                size=10, color=GOLD if i == 7 else MUTED)
        ax.text(-1.06, i, f"{i+1}", ha="center", va="center",
                size=10, color=MUTED)
        for j in TERMS:
            fill = BASE
            if j == 0:
                fill = TEAL
            elif i == 7:
                fill = accent
            elif (i, j) in marks:
                fill = PINK if overlay else "#7d98ba"
            pivot = i == 7 and j == 0
            pixel(ax, i, j, GOLD if pivot else fill, "8" if pivot else None)


def explanation(fig):
    label(fig, .045, .245, "Why only the eighth prime fits both steps", 18, weight="bold")
    label(fig, .045, .204,
          "A multiple of 17 would break a line. These are the possible starting positions after that single check.",
          14, MUTED)
    ax = fig.add_axes([.045, .038, .906, .145])
    ax.set(xlim=(-3.55, 18), ylim=(1.67, -1.7))
    ax.axis("off")
    for y, (name, step, color) in enumerate((("Step A", A, BLUE), ("Step B", B, LILAC))):
        ax.text(-3.55, y, name, ha="left", va="center", color=color, size=14, weight="bold")
        for i, p in enumerate(ANCHORS):
            accepted = all((p+j*step) % 17 for j in TERMS)
            if y == 0:
                ax.text(i, -1, str(i+1), ha="center", va="center", size=11,
                        color=GOLD if p == PIVOT else MUTED)
            pixel(ax, i, y, GOLD if p == PIVOT else color if accepted else BASE,
                  str(i+1) if accepted else None)
    ax.text(13.2, .12, f"{PIVOT:,}", ha="left", va="center", size=18, weight="bold", color=GOLD)
    ax.text(13.2, 1.02, "Remainder 12 modulo 17", ha="left", va="center", size=12.5, color=MUTED)


def original_square():
    saved = square.original()
    with redirect_stdout(None):
        possible, choices = square.completions(saved)
    best = max(choices, key=len)
    factors = {}
    for z in square.GRID.keys()-saved:
        value = square.CENTER+z
        factors[z] = next(p for p in range(2, isqrt(value)+1) if value % p == 0)
    assert {z for z in square.GRID if factors.get(z, 24) > 23} == best
    assert {z for z in square.GRID if factors.get(z, 24) > 17} == possible
    assert len(best-saved) == 23
    fig = plt.figure(figsize=(16.4, 10), facecolor=DARK)
    label(fig, .045, .915, "How the original 13 × 13 square gets its 35 primes", 26, weight="bold")
    label(fig, .045, .86, "Down one row adds 30,030. Across one column adds 1. Each numbered cell shows its smallest prime divisor.", 14.5, MUTED)
    ax = fig.add_axes([.034, .046, .58, .755])
    ax.set(xlim=(-7.9, 10.5), ylim=(12.74, -1.8), aspect="equal")
    ax.axis("off")
    for x in square.COLUMNS:
        ax.text(x, -1.06, str(x) if x <= 0 else f"+{x}", color=MUTED,
                va="center", ha="center", size=11)
    for z, (row, x) in square.GRID.items():
        if x == 0:
            ax.text(-7.22, row-1, str(row), color=MUTED, va="center", ha="right", size=11)
            ax.text(10.4, row-1, f"{square.CENTER+z:,}", family="monospace",
                    color=GOLD if row == 8 else MUTED, size=12, va="center", ha="right")
        value = factors.get(z, 0)
        if z in saved:
            fill = GOLD if square.CENTER+z == PIVOT else TEAL
        elif z in best:
            fill = BLUE
        elif value == 17:
            fill = PINK
        elif z in possible:
            fill = LILAC
        else:
            fill = BASE
        pixel(ax, x, row-1, fill, str(value) if value > 13 else None)
    label(fig, .65, .764, "35 actual primes", 18, TEAL, weight="bold")
    label(fig, .65, .716, "The gold cell is 15,143,833, the eighth\nprime on the center line.", 13.5, MUTED, va="top")
    label(fig, .65, .57, "23 composites with larger factors", 16.5, BLUE, weight="bold")
    label(fig, .65, .525, "Their smallest divisors exceed 23. Together\nwith the 35 primes, these 58 positions can\npass any finite sieve after translation.", 13.5, MUTED, va="top")
    label(fig, .65, .36, "3 alternatives", 18, LILAC, weight="bold")
    label(fig, .65, .315, "Each can join the 35 in a different layout.\nNone fits the unique 58-cell layout.", 13.5, MUTED, va="top")
    label(fig, .65, .187, "4 fixed gaps", 18, PINK, weight="bold")
    label(fig, .65, .142, "Keeping all 35 primes forces these four\npositions to be divisible by 17.", 13.5, MUTED, va="top")
    fig.savefig(Path(__file__).with_name("prime_thirteen_compatibility.png"), dpi=220)
    plt.close(fig)


def main():
    original_square()
    left, right = picture(U), picture(V)
    common = left & right
    assert (len(left), len(right), len(common), len(common-CROSS)) == (48, 47, 29, 4)
    fig = plt.figure(figsize=(18, 11.4), facecolor=DARK)
    label(fig, .044, .925, f"Three prime lines meet at {PIVOT:,}", 30, weight="bold")
    label(fig, .045, .874, "The original 13 primes run across the top in steps of 30,030. Each new line runs down column 8.", 16, MUTED)
    panel(fig, .045, "Step A   ·   48 primes", f"Down one row adds {A:,}", left, BLUE)
    panel(fig, .36, "Step B   ·   47 primes", f"Down one row adds {B:,}", right, LILAC)
    panel(fig, .675, "Overlay   ·   29 matches", "25 on the lines + 4 extra positions in pink", common, INK, True)
    label(fig, .045, .304, "A continues to a 14th prime", 13.5, BLUE, weight="bold")
    label(fig, .36, .304, "B stops at 13 primes", 13.5, LILAC, weight="bold")
    label(fig, .675, .304, "Extra matches in columns 9 and 13", 13.5, PINK, weight="bold")
    fig.add_artist(plt.Line2D([.045, .954], [.284, .284], color=RULE, linewidth=1))
    explanation(fig)
    fig.savefig(Path(__file__).with_name("prime_thirteen_junction.png"), dpi=220)
    plt.close(fig)


if __name__ == "__main__":
    main()
