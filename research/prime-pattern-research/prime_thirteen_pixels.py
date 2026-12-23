"""Check the saved column's neighborhood and all aligned overlays on the full grid."""

from argparse import ArgumentParser
from collections import Counter
from csv import DictReader
from math import gcd, isqrt
from pathlib import Path

from flint import fmpz
from gmpy2 import is_prime

from prime_line_13 import START, GAP
from structure import primes_through

OFFSETS = range(-13, 18)
TARGET = (-6, -2, 0, 4, 6)


def clear(a):
    return tuple(x for x in OFFSETS if gcd(a+x, GAP) == 1)


def pixels(a, step):
    result = set()
    for x in OFFSETS:
        for i in range(13):
            n = a+i*step+x
            flag = bool(fmpz(n).is_prime())
            assert flag == bool(is_prime(n))
            if x == 0:
                assert flag
            elif flag:
                assert gcd(a+x, step) == 1
                result.add((i, x))
    return result


def direct_count(a, step, radius, primes):
    """Recheck each row by division, independently of the column overlay."""
    total = 0
    for n in range(a, a+13*step, step):
        for x in range(n-radius, n+radius+1):
            for p in primes:
                if p*p > x:
                    total += 1
                    break
                if x % p == 0:
                    break
    return total


def plot(leaders):
    import matplotlib as mpl
    mpl.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    ink, muted = "#14283e", "#455d75"
    center, side, shaded, blocked = "#007566", "#3869b2", "#cbd9e9", "#ecf1f6"
    fig = plt.figure(figsize=(12.4, 8.1), facecolor="white")
    fig.text(.048, .923, "The two densest 13 × 13 prime squares", size=25,
             color=ink, weight="bold")
    fig.text(.049, .874, "Of 596 windows through 536,838,145 with a prime in every center cell. Each step right adds one.",
             size=12, color=muted)
    for left, (score, first, step) in zip((.05, .54), leaders, strict=True):
        fig.text(left, .791, f"{score} primes", size=19, color=ink, weight="bold")
        fig.text(left, .75, f"Start {first:,}   ·   Step down {step:,}", size=12, color=muted)
        ax = fig.add_axes([left, .107, .401, .608])
        ax.set(xlim=(-6.5, 6.5), ylim=(12.5, -.5))
        ax.axis("off")
        hits = pixels(first, step)
        for x in range(-6, 7):
            for row in range(13):
                color = blocked if gcd(first+x, GAP)>1 else shaded
                if x == 0:
                    color = center
                elif (row, x) in hits:
                    color = side
                ax.add_patch(Rectangle((x-.459, row-.459), .918, .918, facecolor=color, linewidth=0))
            ax.text(x, 13.08, f"{x:+d}" if x else "0", ha="center", va="center",
                    color=ink if x == 0 else muted, size=10)
    for x, label, color in [(.05, "Center prime", center), (.269, "Neighboring prime", side),
                            (.529, "Other composite", shaded), (.768, "Factor of 13 or less", blocked)]:
        fig.add_artist(Rectangle((x, .018), .014, .021, transform=fig.transFigure, facecolor=color))
        fig.text(x+.021, .0285, label, size=11, va="center", color=ink)
    fig.savefig(Path(__file__).with_name("prime_thirteen.png"), dpi=210)


def main():
    parser = ArgumentParser()
    parser.add_argument("--plot", action="store_true")
    args = parser.parse_args()
    residues = [r for r in range(GAP) if gcd(r, GAP) == 1]
    assert [r for r in residues if (r+2) % 105 == (r+10) % 143 == 0] == [START % GAP]
    assert clear(START) == TARGET
    print("Coprime, exact shape, contains all five", len(residues),
          sum(clear(r) == TARGET for r in residues),
          sum(set(TARGET) <= set(clear(r)) for r in residues))
    source = pixels(START, GAP)
    print("Adjacent primes per column, per row", sorted(Counter(x for i, x in source).items()),
          sorted(Counter(i for i, x in source).items()))
    with Path(__file__).with_name("prime_thirteen.csv").open() as f:
        lines = [tuple(map(int, row.values())) for row in DictReader(f)]
    assert len(lines) == 494
    windows = []
    radii = {r: [] for r in range(2, 13, 2)}
    for length, first, step, last in lines:
        assert last == first+(length-1)*step
        for k in range(length-12):
            a = first+k*step
            other = pixels(a, step)
            common = other & source
            for r, scores in radii.items():
                scores.append((13+sum(abs(x) <= r for _, x in other), a, step))
            if clear(a) == TARGET:
                print("Same pattern", a, step, sorted(common),
                      "extra fixed factors", [gcd(a+x, step) for x in TARGET])
            near = [(i, x) for i, x in other if abs(x) <= 6]
            windows.append((a, step, len(common), len(other), len(near),
                            len(set(i for i, x in near))))
    assert len(windows) == len(set(windows)) == 596
    primes = primes_through(isqrt(536_838_145+17)+200)
    assert primes[-1]**2 > 536_838_145+17
    for first, step, _, _, close, _ in windows:
        assert direct_count(first, step, 6, primes) == 13+close
    leaders = sorted(radii[6], reverse=True)[:2]
    assert leaders == [(35, START, GAP), (32, 2_280_917, 870_870)]
    if args.plot:
        plot(leaders)
    for radius, scores in radii.items():
        current = 13+sum(abs(x) <= radius for _, x in source)
        print("Radius, saved score, better, ties, best", radius, current,
              sum(n>current for n, *_ in scores), sum(n==current for n, *_ in scores), max(scores))
    ref, = (w for w in windows if w[:2] == (START, GAP))
    for index, name in enumerate(["Aligned", "All neighbors", "Within six", "Rows with close neighbor"], 2):
        best = max(row[index] for row in windows if row != ref)
        print(name, "saved, better, tied including saved, best other, examples",
              ref[index], sum(w[index] > ref[index] for w in windows),
              sum(w[index] == ref[index] for w in windows), best,
              [w[:2] for w in windows if w[index] == best and w != ref][:5])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    main()
