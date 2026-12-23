"""Peak work of the signed parity ring under every two-slot T4 role placement."""

from collections import Counter
from typing import NamedTuple

from gfn_floor_placement import ROLES, assignments
from gfn_skip_counts import CARRIES, COLUMNS, MIDDLE, TILES


class Costs(NamedTuple):
    carry: int
    forward: int
    held: int
    inverse: int
    middle: int
    dispatch: tuple[int, int, int]

    def visits(self):
        columns = (self.forward + self.inverse) * TILES + self.held - self.inverse
        fx, hx, ix = self.dispatch
        fees = (TILES + 4) * fx + hx + (TILES - 1) * ix
        core = CARRIES * TILES * self.carry + COLUMNS * columns + MIDDLE * self.middle
        return core, core + COLUMNS * fees


ORIGINAL = Costs(679, 806, 787, 804, 2582, (15, 13, 10))
FOLDED = Costs(711, 724, 709, 725, 1604, (21, 19, 16))
SKIPPED = Costs(747, 635, 644, 659, 1452, (23, 21, 17))
WARPS = 16
SMS = 40


def cost_interval(pairs, sites, dispatch, role_test):
    """Return total work with zero and one carry warp of startup, respectively."""
    fx, hx, ix = sites.dispatch if dispatch else (0, 0, 0)
    forward = sites.forward + fx
    inverse = sites.inverse + ix
    carry = sites.carry
    phases = (
        (1, inverse, sites.held + hx, 0),
        (1, inverse, fx, carry),
        (TILES - 3, inverse, forward, carry),
        (2, fx, forward, carry),
        (1, fx, forward, 0),
    )
    total = MIDDLE * sites.middle
    for epoch, (repeats, i, f, c) in enumerate(phases):
        weights = {r: WARPS * (w + role_test) for r, w in zip("IFC", (i, f, c), strict=True)}
        loads = [sum(weights[r] for r in pair) for pair in pairs]
        peak = max(loads)
        if epoch == 1:
            startup = max(load + pair.count("C") * carry
                          for load, pair in zip(loads, pairs, strict=True)) - peak
        if epoch == 2 and sites.middle == SKIPPED.middle:
            winners = {pair for pair, load in zip(pairs, loads, strict=True) if load == peak}
            expected = next(pair for pair in ("CC", "IC", "FC", "II", "IF", "FF") if pair in pairs)
            assert winners == {expected}
        total += repeats * peak * SMS
    return total, total + startup * SMS


def savings(before, after):
    return 100 * (before - after) / before


def extremes(pairs, control, candidate, dispatch=True, role_test=0):
    old = [cost_interval(p, control, dispatch, 0) for p in pairs]
    new = [cost_interval(p, candidate, dispatch, role_test) for p in pairs]
    same_min = min(savings(a, d) for (a, _), (_, d) in zip(old, new, strict=True))
    same_max = max(savings(b, c) for (_, b), (c, _) in zip(old, new, strict=True))
    changed_min = savings(min(a for a, _ in old), max(d for _, d in new))
    changed_max = savings(max(b for _, b in old), min(c for c, _ in new))
    assert changed_min <= same_min <= same_max <= changed_max
    return same_min, same_max, changed_min, changed_max


def carry_threshold(pairs, *, reassign):
    """First integer surcharge on the new carry to exhaust its smallest margin."""
    index = 2 if reassign else 0
    low, high = 0, 256
    while high - low > 1:
        extra = (low + high) // 2
        heavier = SKIPPED._replace(carry=SKIPPED.carry + extra)
        bounds = extremes(pairs, FOLDED, heavier, role_test=1)
        if bounds[index] > 0:
            low = extra
        else:
            high = extra
    assert 0 < low < high < 256
    return high


def report():
    assert ORIGINAL.visits() == (233367712, 234516288)
    assert FOLDED.visits() == (184146432, 185844128)
    hist = Counter(tuple(r for r, n in zip(ROLES, row, strict=True) if n) for row in assignments())
    assert (hist.total(), len(hist)) == (20952, 352)
    print("Role histograms, supports, supports with carry pair",
          hist.total(), len(hist), sum("CC" in p for p in hist))
    print("Savings %, same placement low/high, reassigned low/high")
    for delta in range(3):
        new = SKIPPED._replace(carry=SKIPPED.carry - delta)
        assert new.visits() == (172673888 - delta * CARRIES * TILES, 174509920 - delta * CARRIES * TILES)
        print("Carry sites, reduction vs original arithmetic %", new.carry,
              savings(ORIGINAL.visits()[0], new.visits()[0]))
        for label, baseline, fees, role in (
            ("folded", FOLDED, True, 0),
            ("folded + role test", FOLDED, True, 1),
            ("folded bodies only", FOLDED, False, 0),
            ("original", ORIGINAL, True, 0),
            ("original disabled sites free", ORIGINAL._replace(middle=2194), True, 0),
        ):
            bounds = extremes(hist, baseline, new, fees, role)
            print(label, *(round(x, 8) for x in bounds))
        for present in (True, False):
            group = [p for p in hist if ("CC" in p) == present]
            low, high, *_ = extremes(group, FOLDED, new)
            print("Carry pair", present, round(low, 8), round(high, 8))
    print("First carry surcharges to erase ×1 margin, reassigned, paired, unpaired",
          carry_threshold(hist, reassign=True),
          carry_threshold([p for p in hist if "CC" in p], reassign=False),
          carry_threshold([p for p in hist if "CC" not in p], reassign=False))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable placement checks")
    report()
