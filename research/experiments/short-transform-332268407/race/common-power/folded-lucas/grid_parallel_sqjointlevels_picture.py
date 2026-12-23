"""Plot the actual central diagonal sample and the nine odd counts."""
from base64 import b64decode
from pathlib import Path
import re
from tempfile import TemporaryDirectory

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.patches import Rectangle

from grid_parallel_sqjointlevels import VIEWER, buckets, signature, viewer_sieve
from grid_proth_patterns import AMBER, BG, DARK, GREEN, MUTED, WHITE

OUTPUT = VIEWER.with_name("Two false hits on the diagonal.png")


def draw(fonts):
    diagonal, _, _ = viewer_sieve()
    hits = []
    for u, n, prime in diagonal:
        counts = buckets(n)
        assert (signature(counts, 8) == 1) == bool(prime)
        if counts.total() % 2:
            hits.append((u, n, prime, counts))
    assert len(hits) == 9 and [u for u, n, prime, c in hits if not prime] == [22, 28]

    fig = plt.figure(figsize=(16, 9.2), facecolor=BG)

    def label(x, y, words, size=13, color=WHITE, bold=False, align="left"):
        fig.text(x, y, words, va="center", ha=align, color=color,
                 fontproperties=fonts[int(bold)], fontsize=size)

    def box(x, y, w, h, color):
        fig.add_artist(Rectangle((x, y), w, h, facecolor=color, lw=0,
                                 transform=fig.transFigure))

    label(.045, .935, "Two of nine diagonal hits are composite", 28, bold=True)
    label(.045, .877, "From 1, move 2u² steps up and left on the 32,767-column grid. Each step adds 32,768. The opposite direction repeats the same numbers.", 13.5, MUTED)
    label(.045, .803, "60 sampled positions", 16, bold=True)
    for left, color, word in ((.345, GREEN, "7 primes"), (.485, AMBER, "2 false hits"),
                              (.645, "#536d87", "51 other composites")):
        box(left, .793, .0115, .02, color)
        label(left+.018, .803, word, 12.5)
    label(.955, .803, "Gaps skip multiples of 3", 11.5, MUTED, align="right")
    picked = {u for u, n, prime, counts in hits}
    for u, n, prime in diagonal:
        x = .0495 + .01012*(u-1)
        color = GREEN if prime else (AMBER if u in picked else "#536d87")
        box(x-.00405, .742, .0081, .026, color)
        if u in picked:
            label(x, .718, str(u), 10.2, color, True, "center")
    label(.952, .718, "u = 1 to 90", 10.5, MUTED, align="right")

    label(.045, .645, "Why the two extra hits appear", 18, bold=True)
    label(.045, .594, "Each hit has an odd number of ways to write n = x² + y² with positive x and y and odd x. The colored cells count ways by the largest power of 2 dividing y.", 12.8, MUTED)
    labels = ["Steps from 1", "Number n", "4", "8", "16", "32 to 128", "256 or higher", "Total ways"]
    for i, title in enumerate(labels):
        label(.045, .526-.049*i, title, 12.8, WHITE if i in (0, 7) else MUTED, i in (0, 7))
    for j, (u, n, prime, c) in enumerate(hits):
        x = .222+.086*j
        color = GREEN if prime else AMBER
        values = [c[2], c[3], c[4], sum(c[d] for d in range(5, 8)), sum(v for d, v in c.items() if d >= 8)]
        assert sum(values) == c.total()
        label(x, .526, f"{2*u*u:,}", 13.4, color, True, "center")
        label(x, .477, f"{n:,}", 11.1, WHITE, False, "center")
        for i, count in enumerate(values):
            y = .428-.049*i
            fill = DARK if not count else (GREEN if i == 4 else AMBER)
            box(x-.0416, y-.022, .0832, .044, fill)
            if count:
                label(x, y, str(count), 13.6, BG, True, "center")
        label(x, .183, str(c.total()), 14, color, True, "center")

    label(.045, .103, "The hits at steps 968 and 1,568 both have a factor of 25.", 17, AMBER, True)
    label(.045, .054, "Each prime has only one representation. The two composites have additional representations with y divisible by smaller powers of 2.", 13.2, MUTED)
    fig.savefig(OUTPUT, facecolor=BG, dpi=180)
    plt.close(fig)
    print(OUTPUT)


if __name__ == "__main__":
    html = VIEWER.read_text()
    with TemporaryDirectory() as folder:
        fonts = []
        for weight in (400, 600):
            path = Path(folder) / f"Inter-{weight}.ttf"
            pattern = rf"font-family:Inter;font-weight:{weight};src:url\(data:font/ttf;base64,([A-Za-z0-9+/=]+)"
            path.write_bytes(b64decode(re.search(pattern, html).group(1)))
            fonts.append(FontProperties(fname=path))
        draw(fonts)
