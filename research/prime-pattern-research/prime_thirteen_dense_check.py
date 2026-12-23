"""Independently replay the six-neighbor rule on two fresh 13-row samples."""

from collections import Counter
from fractions import Fraction

from flint import ctx

from prime_thirteen_geometry_check import D, labels, population
from prime_thirteen_survival_check import digest, products


PANELS = ((8, 250_000_000), (16, 290_000_000))


def freeze(panel):
    picks = {"dense": [], "uniform": [], "direct": []}
    quotas = []
    for stripe in panel.stripes:
        dense = [x for x in stripe if panel.masks[x].bit_count() >= 6]
        slots = len(dense)
        quotas.append(slots)
        order = sorted(stripe, key=panel.priority.get)
        deep = [x for x in order if x in panel.deep]
        assert len(deep) >= slots
        picks["dense"].extend(dense)
        picks["uniform"].extend(order[:slots])
        picks["direct"].extend(deep[:slots])
    for name, values in picks.items():
        assert len(values) == len(set(values)) == sum(quotas)
        print(panel.power, panel.start, name, len(values), digest(values), flush=True)
    return picks, quotas


def report(panel, picks, quotas):
    proved = labels(panel)
    for name, values in picks.items():
        print(panel.power, name, "hits", len(proved.intersection(values)))

    # Each stripe draws its own quota without replacement. Every proved
    # output survived both screens, so only the denominators change.
    assert proved <= panel.deep
    uniform = Fraction()
    direct = Fraction()
    for stripe, slots in zip(panel.stripes, quotas, strict=True):
        if slots:
            numerator = slots * len(proved.intersection(stripe))
            uniform += Fraction(numerator, len(stripe))
            direct += Fraction(numerator, len(panel.deep.intersection(stripe)))
    for name, expected in (("uniform", uniform), ("direct", direct)):
        print(panel.power, name, "expected hits", expected, float(expected))

    # Use the original 12 oriented positions, keeping reflected masks distinct.
    prime_masks = Counter(panel.masks[x] for x in picks["dense"] if x in proved)
    composite_masks = {panel.masks[x] for x in picks["dense"] if x not in proved}
    mixed = prime_masks.keys() & composite_masks
    print(panel.power, "oriented masks", len(prime_masks.keys() | composite_masks),
          "mixed", len(mixed), "proved in mixed", sum(prime_masks[m] for m in mixed))


def main():
    ctx.threads = 1
    screens = products((719, 4096))
    assert PANELS[0][1] + 96 * 13 * D <= PANELS[1][1]
    frozen = []
    for power, start in PANELS:
        panel = population(power, start, screens, holdout=True)
        frozen.append((panel, *freeze(panel)))
    for panel, picks, quotas in frozen:
        report(panel, picks, quotas)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    main()
