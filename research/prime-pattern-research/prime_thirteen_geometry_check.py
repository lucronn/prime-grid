"""Scalar verification of the reflected prime-neighbor training and holdout panels."""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from hashlib import sha256

from flint import ctx, fmpz
from gmpy2 import gcd, mpz, next_prime
import numpy as np

from prime_thirteen_survival_check import OFFSETS, digest, prime, products


D = 30_030
PANELS = ((8, 60_000_000, 110_000_000), (16, 160_000_000, 210_000_000))
CANONICAL = [min(mask, int(f"{mask:012b}"[::-1], 2)) for mask in range(4096)]


@dataclass
class Panel:
    power: int
    start: int
    stripes: list
    masks: dict
    deep: set
    priority: dict


def population(power, start, screens, *, holdout):
    rng = np.random.Generator(np.random.PCG64(202612232000+power)) if holdout else None
    stripes, raw = [], []
    masks, priority = {}, {}
    deep = set()
    for j in range(96):
        low = start+(13*j+6)*D
        stripe = []
        x = int(next_prime(low-1))
        while x < low+D:
            assert fmpz(x).is_prime()
            raw.append(x)
            draw = rng.random() if holdout else None
            n = mpz(2*x)**power + 1
            if gcd(n, screens[719]) == 1:
                stripe.append(x)
                masks[x] = sum(1 << i for i, delta in enumerate(OFFSETS) if fmpz(x+delta).is_prime())
                if holdout:
                    priority[x] = draw
                if gcd(n, screens[4096]) == 1:
                    deep.add(x)
            x = int(next_prime(x))
        stripes.append(stripe)
    assert raw == sorted(set(raw)) and list(masks) == sorted(masks)
    assert len(priority) == len(set(priority.values()))
    for name, values in (("raw", raw), ("719", masks), ("4096", deep)):
        print(power, start, name, len(values), digest(values))
    packed = np.fromiter(masks.values(), dtype="<u2")
    print(power, start, "masks", len(packed), sha256(packed.tobytes()).hexdigest())
    return Panel(power, start, stripes, masks, deep, priority)


def labels(panel):
    proved = {x for x in panel.masks if prime(x, panel.power)}
    assert proved <= panel.deep
    print(panel.power, panel.start, "proved", len(proved), digest(proved), flush=True)
    return proved


def train(panel):
    proved = labels(panel)
    size = Counter(CANONICAL[mask] for mask in panel.masks.values())
    hits = Counter(CANONICAL[panel.masks[x]] for x in proved)
    return [Fraction(hits[c]+1, size[c]+20) for c in CANONICAL]


def select(panel, scores):
    picks = {"matched": [], "rank": [], "uniform": [], "direct": []}
    for stripe in panel.stripes:
        order = sorted(stripe, key=panel.priority.get)
        slots = len(stripe)//4
        picks["uniform"].extend(order[:slots])
        picks["direct"].extend([x for x in order if x in panel.deep][:slots])
        by_count = [[] for _ in range(13)]
        for x in order:
            by_count[panel.masks[x].bit_count()].append(x)
        earlier = 0
        for group in by_count:
            quota = (earlier+len(group))//4-earlier//4
            earlier += len(group)
            # Stable sorting preserves the shared uniform order on exact ties.
            ranked = sorted(group, key=lambda x: scores[panel.masks[x]], reverse=True)
            picks["matched"].extend(group[:quota])
            picks["rank"].extend(ranked[:quota])
        assert earlier == len(stripe)
    assert len(picks["matched"]) == len(picks["rank"]) == len(picks["uniform"])
    for name, values in picks.items():
        assert len(values) == len(set(values))
        print(panel.power, panel.start, name, len(values), digest(values), flush=True)
    return picks


def main():
    ctx.threads = 1
    screens = products((719, 4096))
    frozen = []
    for power, first, second in PANELS:
        assert first+96*13*D <= second
        scores = train(population(power, first, screens, holdout=False))
        panel = population(power, second, screens, holdout=True)
        frozen.append((panel, select(panel, scores)))
    for panel, picks in frozen:
        proved = labels(panel)
        for name, values in picks.items():
            print(panel.power, panel.start, name, "hits", len(proved.intersection(values)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    main()
