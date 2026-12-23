"""Reconcile the four staggered-fold arms at both benchmark shifts on sm_75."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from gfn_carry_join_native import PIN, measure
from gfn_carry_mid_cost import ROLES, audit
from gfn_carry_stagger import sources
from gfn_skip_bank_issue import paired
from gfn_skip_compact_weights import KEYS, bounds, costs, worst
from gfn_skip_middle_scout_counts import analyze
from gfn_skip_scale_native import fingerprint


ARMS = ("both", "stagger", "bias", "combined")


def inspect(folder, digest):
    arm, point = folder.name.split("_")
    data = sources(arm, point)
    profile, path, exit_visits = measure(folder, data=data)
    digest.update(fingerprint(data).encode())
    for binary in ("square.cubin", "exit.cubin"):
        digest.update(sha256((folder/binary).read_bytes()).digest())
    decoded = audit(folder)
    for key, counter in zip(KEYS, ("visits", "distance", "wait"), strict=True):
        assert profile[key] == tuple(decoded[role][counter] for role in ROLES)
    usage, _, branches, middle = analyze(folder)
    assert usage[1:] == (3, 0, 0, 0, 0)
    assert all(profile[key][-1] == middle[key] for key in profile)
    assert path == 1_000_573
    return profile, exit_visits, decoded, usage[0], branches


def compare(pilot, replica):
    records = {}
    for arm in ARMS:
        digest = sha256()
        records[arm] = inspect(pilot/(arm+"_one"), digest)
        assert records[arm] == inspect(replica/(arm+"_four"), digest)
        print(arm, digest.hexdigest())
        if arm == "both":
            assert digest.hexdigest() == PIN
    control, exit_visits, prior, _, _ = records["both"]
    assert tuple(sum(control[k]) for k in KEYS) == (130_031_784, 321_721_512, 6_209_136)
    assert exit_visits == 146_705_093
    baseline = costs(control)
    limits = bounds(baseline)
    for arm, (profile, last, decoded, registers, branches) in records.items():
        assert all(profile[k] == control[k] for k in ("loads", "bytes"))
        assert all(decoded[role] == prior[role] for role in ROLES[:-1])
        assert last-exit_visits == profile["visits"][-1]-control["visits"][-1]
        print(arm, "visits, distance, waits, exit, registers",
              *(sum(profile[k]) for k in KEYS), last, registers)
        for group, row in branches.items():
            print(group, *(row[k] for k in KEYS))
        if arm == "both":
            continue
        for k in KEYS:
            before, after = paired(control[k]), paired(profile[k])
            assert len(before) == len(after) == 352
            changes = [100*(b/a-1) for a, b in zip(before, after, strict=True)]
            print(k, "aggregate and peak changes %, higher peaks",
                  round(100*(sum(profile[k])/sum(control[k])-1), 6),
                  round(min(changes), 6), round(max(changes), 6), sum(v > 0 for v in changes))
        total, (peak, pair, weights) = worst(costs(profile), baseline, limits)
        print("Largest relative costs", total, peak, pair, weights)
        row, old = decoded["middle"], prior["middle"]
        changes = {k[1]: row[k]-old[k] for k in row.keys() | old.keys()
                   if isinstance(k, tuple) and k[0] == "count" and row[k] != old[k]}
        assert sum(changes.values()) == last-exit_visits
        print("Middle opcode changes", sorted(changes.items()))
        if arm == "stagger":
            assert last == exit_visits and row["distance"] > old["distance"] and row["wait"] < old["wait"]
            print("Extra distance per avoided wait",
                  Fraction(row["distance"]-old["distance"], old["wait"]-row["wait"]))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable native and arithmetic checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("pilot", type=Path)
    parser.add_argument("replica", type=Path)
    args = parser.parse_args()
    compare(args.pilot, args.replica)
