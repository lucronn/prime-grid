"""Protected three-span dispatch, suffix repair, and finite fault replays."""

from collections import Counter
from itertools import product
from math import comb, gcd, prod

from gfn_discovery_pair_recovery import Seen


PAID = 8


def triple(seed, original, merged, fresh, *, modulus, diagnose):
    """Resolve three spans or return None to quarantine this job."""
    return resolve_group(3, seed, original, merged, fresh, modulus=modulus, diagnose=diagnose)


class Unresolved(Exception):
    """End an unflagged primary after the protected comparison rejects it."""


def resolve_group(size, seed, original, merged, fresh, *, modulus, diagnose, conflict=None):
    """Resolve an ordered group, keeping any provisional records isolated.

    original(index, start) and fresh(index, start) return Seen records.
    Only the local and nonzero tests gate staging. On fallback, diagnose
    consumes one session and supplies the individual weighted verdicts
    from the isolated records before any repairs. Unstaged originals
    and all fresh calls use ordinary individual tests. The callbacks
    reserve their respective budgets before work and raise on denial.
    conflict, if present, runs within the successful paid dispatch.
    """
    if size < 1 or modulus < 2 or not seed % modulus:
        raise ValueError("invalid initial residue")
    seed %= modulus

    def checked(dispatch, index, start):
        record = dispatch(index, start)
        if record.seed % modulus != start:
            raise ValueError("wrong input residue")
        return Seen(start, record.end % modulus, record.local, record.individual)

    start = seed
    staged = []
    for i in range(size):
        record = checked(original, i, start)
        staged.append(record)
        if not record.local or not record.end:
            break
        start = record.end
    else:
        if merged(*staged):
            return start

    verdicts = diagnose(tuple(staged))
    resolved = [Seen(r.seed, r.end, r.local, verdict)
                for r, verdict in zip(staged, verdicts, strict=True)]
    start = seed
    for i in range(size):
        record = resolved[i] if i < len(resolved) else checked(original, i, start)
        if record.seed == start and record.passed:
            start = record.end
            continue
        for _ in range(PAID):
            replacement = checked(fresh, i, start)
            if replacement.passed:
                if (conflict is not None and i+1 < len(staged) and record.seed == start
                        and record.end != replacement.end and conflict(record.end, replacement.end)):
                    raise Unresolved
                start = replacement.end
                break
        else:
            return None
    return start


# The toy spans have two chunks of widths 2 and 3, and zero corrections.
# "coherent" changes both transitions to pass the local test. "drop"
# zeros one CRT component when the other coordinates can be preserved.
TRANSITIONS = {"first", "last", "zero", "coherent", "drop"}
DEFECTS = ("clean", "first", "last", "zero", "coherent", "drop", "local", "weighted")


def faults(defect):
    return int(defect != "clean")+int(defect == "coherent")


def attempt(start, defect, components):
    modulus = prod(components)
    sample = pow(start, 4, modulus)
    if defect in ("first", "coherent"):
        sample = (sample+1) % modulus
    elif defect == "zero":
        sample = 0
    elif defect == "drop":
        rest = modulus//components[0]
        sample = sample*components[0]*pow(components[0], -1, rest) % modulus
    end = pow(sample, 8, modulus)
    local = start**4*sample**7 % modulus
    if defect == "last":
        end = (end+1) % modulus
    elif defect == "coherent":
        end = local
    tag = (sample+int(defect == "weighted")) % modulus
    if defect == "inverse":
        tag = pow(sample+1, -1, modulus)
    single = end == start**8*tag**6 % modulus
    return Seen(start, end, (end == local) ^ (defect == "local"), single), tag


class Denied(Exception):
    """Raised before a booked session or paid attempt would exceed its cap."""


def replay(components, seed, initial, repairs=((), (), ()), *, joint=False,
           damaged_diagnosis=None, tickets=24, sessions=1, aliases=False, marked=False):
    """Replay the actual controller, charging each prefix through its next request."""
    modulus = prod(components)
    counts = Counter()
    tags = []
    paid = [0, 0, 0]
    exposure = [0, 0, 0]
    paid_faults = first_a_fault = 0

    def check_request(number):
        # Even a denied request must already have a source of funding.
        if marked:
            assert number <= 3*PAID
            return
        original_faults = sum(exposure)
        changed_a = original_faults >= 2 and initial[0] in TRANSITIONS
        first_repair = exposure[0] and first_a_fault
        extra = bool(changed_a or first_repair)
        total = original_faults+paid_faults
        assert number <= total+extra
        if number > total:
            counts["surcharge needed"] += 1
            assert exposure[0] >= 2 or first_repair
            counts["original A" if exposure[0] >= 2 else "paid A"] += 1

    def original(i, start):
        assert i == len(tags)
        exposure[i] += faults(initial[i])
        record, tag = attempt(start, initial[i], components)
        tags.append(tag)
        if counts["sessions"]:
            counts["unstaged"] += 1
        return record

    def merged(a, b, c):
        exposure[2] += int(joint)
        expected = seed**8*prod(tags)**6*(a.end*b.end)**7 % modulus
        counts["joint"] += 1
        success = (expected == c.end) ^ joint
        if success and not (a.passed and b.passed and c.passed):
            counts["joint only"] += 1
        return success

    def diagnose(records):
        assert not any(paid) and not counts["sessions"]
        check_request(1)
        if not sessions:
            raise Denied("diagnostic")
        counts["sessions"] += 1
        counts["staged"] = len(records)
        verdicts = [record.individual for record in records]
        if damaged_diagnosis is not None:
            # A later diagnostic fault is distinct from the triggering fault.
            # Its exposure belongs to the latest staged dispatch.
            exposure[len(records)-1] += 1
            verdicts[damaged_diagnosis] ^= True
        return tuple(verdicts)

    def fresh(i, start):
        nonlocal paid_faults, first_a_fault
        assert counts["sessions"] == 1 and paid[i] < PAID
        check_request(1+sum(paid))
        if sum(paid) == tickets:
            raise Denied("ticket")
        defect = repairs[i][paid[i]] if paid[i] < len(repairs[i]) else "clean"
        if i == 0 and not paid[i]:
            first_a_fault = faults(defect)
        paid_faults += faults(defect)
        paid[i] += 1
        record = attempt(start, defect, components)[0]
        if aliases:
            return Seen(start+modulus, record.end+modulus, record.local, record.individual)
        return record

    try:
        end = triple(seed, original, merged, fresh, modulus=modulus, diagnose=diagnose)
    except Denied as failure:
        counts["denied "+failure.args[0]] += 1
    else:
        if end is None:
            assert PAID in paid
            counts["quarantined"] += 1
        else:
            assert end and len(tags) == 3
            for component in components:
                residue = end % component
                if residue:
                    assert gcd(residue, component) == 1
                    assert residue == pow(seed, 32**3, component)
                elif gcd(seed, component) == 1:
                    counts["unit losses"] += 1
    if sum(exposure) == 3:
        assert exposure == [1, 1, 1]
        counts["one fault per span"] += 1
    else:
        assert sum(exposure) <= 2 or marked
    counts["runs"] += 1
    counts["paid"] = sum(paid)
    return tuple(paid), counts


def controls():
    clean = ("clean",)*3
    # Both following spans pass on a wrong midpoint. All three must be repaired.
    altered = ("coherent", "clean", "clean")
    used, info = replay((11,), 1, altered)
    assert used == (1, 1, 1) and info["surcharge needed"]
    # The middle repair can also rejoin the original chain exactly.
    assert replay((17,), 1, altered)[0] == (1, 1, 0)
    weighted = ("weighted", "clean", "clean")
    assert replay((11,), 1, weighted, aliases=True)[0] == (1, 0, 0)
    # An accepted one-fault repair can erase a component on a composite.
    used, info = replay((2, 5), 1, weighted, (("drop",), (), ()))
    assert used == (1, 1, 1) and info["surcharge needed"] and info["unit losses"]
    # Two corrupted tags cancel in the combined equation, with exact arithmetic.
    cancelled = ("weighted", "inverse", "clean")
    used, info = replay((11,), 1, cancelled)
    assert not sum(used) and info["joint only"] and not info["sessions"]
    used, info = replay((11,), 1, clean, joint=True)
    assert not sum(used) and info["sessions"]
    assert replay((11,), 1, clean, joint=True, sessions=0)[1]["denied diagnostic"]
    assert replay((11,), 1, ("local", "clean", "clean"))[1]["unstaged"] == 2
    assert replay((11,), 1, ("clean", "zero", "clean"))[1]["unstaged"] == 1
    # Two faults during C can trigger a spurious A repair. A clean
    # repair preserves B. A changed paid result still fits three faults.
    late = ("clean", "clean", "weighted")
    assert replay((2, 5), 1, late, damaged_diagnosis=0)[0] == (1, 0, 1)
    used, info = replay((2, 5), 1, late, (("drop",), (), ()), damaged_diagnosis=0)
    assert used == (1, 1, 1) and not info["surcharge needed"]
    used, info = replay((11,), 1, ("weighted", "weighted", "clean"), joint=True)
    assert not sum(used) and info["one fault per span"] and info["joint only"]
    # A completely nilpotent contaminated seed can force a clean quarantine.
    assert replay((9,), 3, clean, marked=True)[1]["quarantined"]
    # Use seven failures before each final paid call. The first one on
    # each span costs two faults; the eighth on C can itself fail.
    chain = ("coherent",)+("local",)*6
    for last in ("clean", "zero"):
        repairs = (chain, chain, chain+(last,))
        used, info = replay((11,), 1, altered, repairs)
        assert used == (8, 8, 8) and info["quarantined"] == (last == "zero")
        for limit in range(24):
            used, info = replay((11,), 1, altered, repairs, tickets=limit)
            assert sum(used) == limit and info["denied ticket"]
    # A damaged dispatch identity must never be treated as a failed verdict.
    for bad_retry in (False, True):
        def dispatch(index, start):
            return Seen(start+int(not bad_retry), 1, False, False)

        def wrong(index, start):
            return Seen(start+1, 1, True, True)

        try:
            triple(1, dispatch, None, wrong, modulus=11, diagnose=lambda records: (False,))
        except ValueError as exc:
            assert str(exc) == "wrong input residue"
        else:
            raise AssertionError("accepted an unrelated checkpoint")
    for a, b, c in product(range(9), repeat=3):
        repeated = comb(a+b+c, 3)-a*b*c
        assert (repeated > 0) == (a+b+c >= 3 and max(a, b, c) >= 2)
    print("Chain, cancellation, quarantine, canonical residues, 49 denials and 729 count triples passed")


def verify():
    counts = Counter()
    originals = [(labels, joint) for labels in product(DEFECTS, repeat=3)
                 for joint in (False, True) if sum(map(faults, labels))+joint <= 2]
    originals.extend((labels, False) for labels in product(DEFECTS, repeat=3)
                     if all(faults(f) == 1 for f in labels))
    for components in ((7,), (11,), (2, 5), (2, 7), (25,), (9, 5)):
        for seed in range(1, prod(components)):
            if not pow(seed, 32, prod(components)):
                continue
            # Every original schedule on every seed. At seed 1 vary the
            # locations of paid faults separately, including two in one call.
            patterns = [((), (), ())]
            if seed == 1:
                patterns += [tuple((defect,) if j == i else () for j in range(3))
                             for i in range(3) for defect in DEFECTS[1:]]
                patterns += [(("local", "drop"), ("coherent",), ("last",))]
            for labels, joint in originals:
                for paid in patterns:
                    _, summary = replay(components, seed, labels, paid, joint=joint)
                    counts.update(summary)
    assert counts["original A"] and counts["paid A"] and counts["unit losses"] and counts["unstaged"]
    print("Triple fault replays", dict(counts))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all replay checks")
    controls()
    verify()
