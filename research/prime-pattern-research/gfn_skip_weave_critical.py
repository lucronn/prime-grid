"""Compare fixed owners with either compiled scratch-row permutation."""

from dataclasses import replace

from gfn_skip_relay_critical import MIDDLE, assigned, fixed_roles, peaks, prices, saving


# I loop, I reuse branch + 1, I back edge, role split, held release, F loop.
PCS = {
    "inverse": (2406, 2676, 2983, 1173, 1769, 1782),
    "forward": (2391, 2671, 2992, 1175, 1775, 1789),
}
TOTALS = {"signal": 157_761_960, "inverse": 156_153_352, "forward": 156_908_744}


def compiled(arm):
    work = prices()
    if arm == "signal":
        return work
    start, wait, back, split, held, forward = PCS[arm]
    # The leader-only bodies and skipped retry tails have the signal lengths.
    inverse_cost = (back+1-start-11)*16+5
    forward_cost = (2368-forward-15)*16+9
    return replace(
        work,
        inverse=[inverse_cost-5*(t < 3)-16*(t == 126) for t in range(127)],
        forward=[forward_cost-16*(t == 127) for t in range(128)],
        start=((split+1-1165+start-2368)*16, (forward-1165)*16),
        held_tail=(forward-held-1)*16,
        bootstrap=1035,
        before_wait=((wait-start)*16,)*127,
        read=((2107-forward-6)*16-9*15,)*128,
    )


def stress(work, role="", extra=0, failures=0):
    """Charge retries at all five sites as fully exposed extra visits."""
    i = 1+extra*(role == "I")
    f = 1+extra*(role == "F")
    c = 1+extra*(role == "C")
    carry = [v*c+20*failures*(0 < t < 127) for t, v in enumerate(work.carry[0])]
    return replace(
        work,
        inverse=[v*i+9*failures*(t >= 3) for t, v in enumerate(work.inverse)],
        forward=[v*f+14*failures for v in work.forward],
        carry=[carry]*32,
        bootstrap=work.bootstrap+40*failures,
        before_wait=tuple(v*i for v in work.before_wait),
        read=tuple(v*f+14*failures for v in work.read),
    )


def aggregate(work):
    load = assigned(work, False)
    return MIDDLE+22*(load["I"]+load["F"])+32*load["C"]


def compare(baseline, trial):
    reference = peaks(assigned(baseline, False))
    changed = peaks(assigned(trial, False))
    deltas = [saving(x, y) for x, y in zip(reference, changed, strict=True)]
    path = fixed_roles(trial)
    return (path, saving(fixed_roles(baseline), path),
            min(deltas), max(deltas), sum(d > 0 for d in deltas), sum(d < 0 for d in deltas))


def audit():
    base = compiled("signal")
    for name, expected in TOTALS.items():
        arm = compiled(name)
        assert aggregate(arm) == expected
        assert aggregate(stress(arm, failures=1)) == expected+145_896
        print(name, assigned(arm, False), expected, "aggregate %", round(saving(aggregate(base), expected), 6),
              "path", fixed_roles(arm),
              "ordinary I F C", arm.inverse[3], arm.forward[1], arm.carry[0][1])
    for name in PCS:
        arm = compiled(name)
        print(name, "extra failure crossover", (aggregate(base)-aggregate(arm))/145_896)
        print("Stress, baseline path, permuted path, % path, % paired min/max, wins, losses")
        for extra in (0, .05, .25):
            for role in ("IFC" if extra else ["fixed"]):
                common = stress(base, role, extra)
                changes = compare(common, stress(arm, role, extra))
                print(role, extra, fixed_roles(common), *(round(x, 6) for x in changes))
        for common, additional in ((1, 0), (10, 0), (25, 0), (0, 1), (0, 5), (0, 10)):
            reference = stress(base, failures=common)
            changed = stress(arm, failures=common+additional)
            print("Failures, common and extra", common, additional, "aggregate %",
                  round(saving(aggregate(reference), aggregate(changed)), 6),
                  *(round(x, 6) for x in compare(reference, changed)))
        for same in (True, False):
            for n in range(1, 26):
                reference = stress(base, failures=n) if same else base
                changes = compare(reference, stress(arm, failures=n))
                if changes[2] <= 0:
                    break
            assert n == (18 if same else 8 if name == "inverse" else 6)
            print("First support losses, common retries?", same, "failures", n, "losses", changes[-1])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable direct-visit checks")
    audit()
