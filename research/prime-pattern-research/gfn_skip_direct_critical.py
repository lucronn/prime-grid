"""Replay the signed carry with the folded middle at fixed block placements."""

from collections import Counter
from dataclasses import replace

from gfn_skip_relay_critical import MIDDLE, assigned, fixed_roles, peaks, saving, supports
from gfn_skip_weave_critical import aggregate, compiled, stress


FOLDED = 63_893_504
EXIT = 158_038_725
RETRY = 145_896


def direct():
    """Per-block charges from the two constant builds in gfn_skip_direct_counts."""
    # Carry edges skip the poll. The leader incurs 15 extra sites on interior tiles.
    carry = [423*16]+[426*16+15]*126+[420*16]
    return replace(
        compiled("inverse"),
        inverse=[568*16+5*(t >= 3)-16*(t == 126) for t in range(127)],
        forward=[573*16+9-16*(t == 127) for t in range(128)],
        carry=[carry]*32,
        bootstrap=1045,
        start=(784, 9920),
        held_tail=(1599-1586-1)*16,
        before_wait=((2496-2226)*16,)*127,
        read=((1927-1599-6)*16-9*15,)*128,
    )


def leaders(work):
    load = assigned(work, False)
    counts = Counter()
    for roles in supports():
        prices = {pair: sum(load[key] for key in pair) for pair in roles}
        winner, = [pair for pair, price in prices.items() if price == max(prices.values())]
        counts[winner] += 1
    return counts


def compare(label, base, trial, old=MIDDLE, new=FOLDED):
    # The shared aggregate and peak counters include the original middle once.
    reference = peaks(assigned(base, False))
    changed = peaks(assigned(trial, False))
    deltas = [saving(x+old-MIDDLE, y+new-MIDDLE)
              for x, y in zip(reference, changed, strict=True)]
    path = fixed_roles(trial)
    percentages = (saving(aggregate(base)+old-MIDDLE, aggregate(trial)+new-MIDDLE),
                   saving(fixed_roles(base), path), min(deltas), max(deltas))
    wins, losses = sum(d > 0 for d in deltas), sum(d < 0 for d in deltas)
    print(label, round(path, 4), *(round(v, 6) for v in percentages), wins, losses)
    return wins, losses


def audit():
    base, trial = compiled("inverse"), direct()
    assert aggregate(base) == 156_153_352 and fixed_roles(base) == 1_203_295
    assert aggregate(trial)+FOLDED-MIDDLE == 143_396_040
    assert EXIT+FOLDED-MIDDLE == 155_040_453
    assert fixed_roles(trial) == 1_192_181
    assert leaders(base) == {"CC": 254, "FC": 98}
    assert leaders(trial) == {"FF": 218, "IF": 94, "II": 40}
    for work, middle in ((base, MIDDLE), (trial, FOLDED)):
        assert aggregate(stress(work, failures=1)) == aggregate(work)+RETRY
        print("Block work, peak roles, path, step, exit", assigned(work, False), leaders(work),
              fixed_roles(work), aggregate(work)+middle-MIDDLE, EXIT+middle-MIDDLE)

    print("Trial, path, % saved aggregate, path, paired min/max, wins, losses")
    carry = replace(base, carry=trial.carry, bootstrap=trial.bootstrap)
    compare("carry only", base, carry, new=MIDDLE)
    compare("middle only", base, base)
    assert compare("pipeline only", base, trial, new=MIDDLE) == (134, 218)
    assert compare("joint", base, trial) == (352, 0)
    for extra in (.05, .25):
        for role in "IFC":
            compare(f"both +{extra:.0%} {role}", stress(base, role, extra), stress(trial, role, extra))

    # Even with all carry tiles free, F starts no earlier than held release + bootstrap.
    ready = trial.start[1]-trial.held_tail+trial.bootstrap
    floor = ready+sum(trial.forward)
    free = stress(trial, "C", -1)
    assert fixed_roles(free) == floor == fixed_roles(trial)-trial.carry[0][0]
    assert compare("direct free C", trial, free, FOLDED) == (0, 0)
    for roles in ("I", "F", "C", "IF"):
        reduced = trial
        for role in roles:
            reduced = stress(reduced, role, -.05)
        compare("direct -5% "+roles, trial, reduced, FOLDED)

    for n in (1, 10, 25):
        compare(f"both +{n} retries", stress(base, failures=n), stress(trial, failures=n))
    # Each new failed poll increases work monotonically. Test adjacent integer thresholds.
    assert fixed_roles(stress(trial, failures=6)) < fixed_roles(base) < fixed_roles(stress(trial, failures=7))
    for n, expected in ((19, 0), (20, 56), (59, 326), (60, 352)):
        _, losses = compare(f"direct +{n} retries", base, stress(trial, failures=n))
        assert losses == expected
    print("Extra uniform failures at aggregate equality",
          (aggregate(base)-aggregate(trial)+MIDDLE-FOLDED)/RETRY)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable placement and path checks")
    audit()
