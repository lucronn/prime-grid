"""Replay the protected endpoint comparison under the grouped recovery policy."""

from collections import Counter
from itertools import combinations, product
from math import gcd, prod

import gmpy2 as mp

import gfn_discovery_triple_scan as scan
from gfn_discovery_triple_recovery import (
    DEFECTS, PAID, Denied, Seen, Unresolved, attempt, faults, resolve_group,
)


def gate(u, v, modulus, bad=()):
    """Compare h*u to h*v with h=u*v. The last argument injects wrong votes."""
    if not (0 < u < modulus and 0 < v < modulus and u != v):
        raise ValueError("need distinct nonzero canonical residues")

    def replica():
        h = u*v % modulus
        return h*u % modulus == h*v % modulus

    return sum(replica() ^ (i in bad) for i in range(5)) >= 3


def votes():
    checked = 0
    for m in range(2, 46):
        for u in range(1, m):
            for v in range(1, m):
                if u == v:
                    continue
                exact = u*v*(u-v) % m == 0
                if exact:
                    assert not mp.is_prime(m)
                for count in range(3):
                    for bad in combinations(range(5), count):
                        assert gate(u, v, m, bad) == exact
                        checked += 1
    for u, v in ((0, 1), (1, 0), (3, 3), (3, 14), (-1, 3), (11, 2)):
        try:
            gate(u, v, 11)
        except ValueError:
            continue
        raise AssertionError("accepted an invalid comparison")
    assert gate(1, 2, 11, (0, 1, 2))  # Third damaged replica defeats the vote.
    assert not gate(1, 6, 10, (0, 1, 2))
    print("Gate checks through two faulty votes, invalid inputs, third-vote controls", checked, 6, 2)


def trial(components, seed, initial, *, paid=None, diagnosis=None, joint=False,
          limit=None, protected=True, aliases=False):
    """Count every prefix through its next request, even a denied ticket."""
    size = len(initial)
    modulus = prod(components)
    original_counts = [0]*size
    requested = [0]*size
    paid_faults = 0
    stats = Counter()
    tags = []

    def original(i, start):
        assert i == len(tags)
        original_counts[i] += faults(initial[i])
        record, tag = attempt(start, initial[i], components)
        tags.append(tag)
        return record

    def merged(*rows):
        original_counts[-1] += int(joint)
        bridge = prod(row.end for row in rows[:-1])
        rhs = seed**8*prod(tags)**6*bridge**7 % modulus
        return (rhs == rows[-1].end) ^ joint

    def diagnose(rows):
        assert sum(original_counts) >= 1 and not sum(requested)
        stats["diagnoses"] += 1
        passed = [r.individual for r in rows]
        last = len(rows)-1
        # Early stop moves the diagnostic charge to the last staged position.
        # Include the planned faults on unstaged originals in the group budget.
        if (diagnosis is not None and diagnosis < len(rows)
                and (sum(map(faults, initial)) <= 1 or not original_counts[last])):
            original_counts[last] += 1
            passed[diagnosis] ^= True
        return passed

    def fresh(i, start):
        nonlocal paid_faults
        number = 1+sum(requested)
        available = sum(original_counts)+paid_faults
        if number > available:
            stats["extra requests"] += 1
            # At most 2 original faults or at most one per dispatch.
            room = max((size-j-2 for j, count in enumerate(original_counts)
                        if count >= 2), default=0)
            if protected:
                assert number <= available+max(0, room)
            elif number > available+max(0, room):
                stats["unfunded"] += 1
        if limit is not None and number > limit:
            raise Denied
        label = (paid or {}).get((i, requested[i]), "clean")
        requested[i] += 1
        paid_faults += faults(label)
        result = attempt(start, label, components)[0]
        if aliases:
            return Seen(start+modulus, result.end+modulus, result.local, result.individual)
        return result

    def conflict(u, v):
        stats["compared"] += 1
        return gate(u, v, modulus)

    try:
        end = resolve_group(size, seed, original, merged, fresh, modulus=modulus,
                            diagnose=diagnose, conflict=conflict if protected else None)
    except Unresolved:
        assert protected and len(components) > 1
        stats["stopped"] += 1
    except Denied:
        assert sum(requested) == limit
        stats["denied"] += 1
    else:
        if end is None:
            assert PAID in requested
            stats["quarantined"] += 1
        else:
            assert end and len(tags) == size
            for c in components:
                if end % c:
                    assert gcd(end, c) == 1
                    assert end % c == pow(seed, 32**size, c)
    assert sum(original_counts) <= 2 or max(original_counts) <= 1, (initial, original_counts)
    assert stats["diagnoses"] <= 1
    stats["trials"] += 1
    stats["grants"] += sum(requested)
    return tuple(requested), stats


def histories():
    failure = ("drop", "weighted", "clean", "clean")
    used, report = trial((2, 5), 1, failure, diagnosis=0, protected=False)
    assert used == (1, 1, 1, 1) and report["unfunded"] == 1
    used, report = trial((2, 5), 1, failure, diagnosis=0)
    assert used == (1, 0, 0, 0) and report["stopped"] == 1
    total = Counter()
    for size in (3, 4):
        for initial in product(DEFECTS, repeat=size):
            errors = list(map(faults, initial))
            if sum(errors) > 2 and max(errors) > 1:
                continue
            schedules = [(None, False, None)]
            if sum(errors) <= 1:
                schedules += [(i, False, None) for i in range(size)]
                schedules += [(None, True, None)]
            if sum(errors) <= 2:
                for i in range(size):
                    for label in DEFECTS[1:]:
                        schedules.append((None, False, {(i, 0): label}))
                    schedules.append((None, False, {(i, 0): "local", (i, 1): "drop"}))
            # Disjoint late damage can falsely reject earlier exact records.
            if sum(errors) == 2 and max(errors) == 1 and not errors[-1]:
                for i in range(size-1):
                    schedules.append((i, False, None))
                    schedules.append((i, False, {(i, 0): "drop"}))
            for diagnosis, joint, paid in schedules:
                for ring, seed in (((11,), 1), ((2, 5), 1), ((9, 5), 1), ((9, 5), 3)):
                    _, summary = trial(ring, seed, initial, paid=paid, diagnosis=diagnosis,
                                       joint=joint, aliases=ring == (9, 5))
                    total.update(summary)
        # Make every span use all eight tickets, and cut it off at every prefix.
        altered = ("coherent",)+("clean",)*(size-1)
        chain = {(i, j): "local" for i in range(size) for j in range(PAID-1)}
        used, summary = trial((11,), 1, altered, paid=chain)
        assert used == (PAID,)*size
        total.update(summary)
        for stop in range(PAID*size):
            _, summary = trial((11,), 1, altered, paid=chain, limit=stop)
            assert summary["denied"]
            total.update(summary)
        chain[size-1, PAID-1] = "zero"
        assert trial((11,), 1, altered, paid=chain)[1]["quarantined"]
    assert total["extra requests"] and total["stopped"] and total["denied"] == 56
    print("Distributed counterexample and guarded replay", dict(total))


def prefix():
    """Connect the gate to a real three-span exponent, including a lost component."""
    base = scan.plan().radix
    bits = 1+3*scan.SPAN
    values = []
    for rounding in (mp.RoundDown, mp.RoundUp):
        with mp.context(precision=bits+160, round=rounding):
            x = mp.mpfr(base)**scan.N/(2*(base//484)**2*11**11)
            words, shift = x.as_mantissa_exp()
            assert words.bit_length()+shift == 332_504_891
            values.append(words >> (words.bit_length()-bits))
    high, other = values
    assert high == other
    for m in (1009, 10007, 1_000_000_007, 1009*1013):
        real = scan.records_for(high, m, False)
        damaged = scan.records_for(high, m, True)
        assert real[-1].end == mp.powmod(3, high, m)
        assert scan.scan(*damaged, m)[0] != damaged[-1].end
        used = []

        def seen(row):
            ok = scan.joint(row.acc, row.seed, 1, scan.SHIFT, scan.MIXED,
                            row.correction, m, True) == row.end
            return Seen(row.seed, row.end, True, ok)

        def fresh(i, start):
            used.append(i)
            assert real[i].seed == start
            return seen(real[i])

        def resolve(rows, flip=False):
            def diagnose(staged):
                verdicts = [r.individual for r in staged]
                if flip:
                    verdicts[0] = not verdicts[0]
                return verdicts

            def original(i, start):
                return seen(rows[i])

            return resolve_group(3, 3, original, lambda *unused: scan.scan(*rows, m)[0] == rows[-1].end,
                                 fresh, modulus=m, diagnose=diagnose, conflict=lambda u, v: gate(u, v, m))

        assert resolve(real) == real[-1].end and not used
        assert resolve(damaged) == real[-1].end
        assert used == [0]+[i for i in (1, 2) if damaged[i].seed != real[i].seed]
        print("Physical prefix, modulus, endpoint, repairs", m, real[-1].end, used)

    # At the first interior observation lose exactly the 1009 component.
    # Project subsequent accumulators and endpoints to that same component mask.
    mask = 1009*pow(1009, -1, 1013)
    projected = [scan.Witness(row.seed*mask % m if i else row.seed, row.end*mask % m,
                              row.acc*mask % m, row.correction) for i, row in enumerate(real)]
    assert all(seen(row).passed for row in projected)
    middle = projected[1]
    projected[1] = scan.Witness(middle.seed, middle.end, (middle.acc+1) % m, middle.correction)
    assert not seen(projected[1]).passed
    assert scan.scan(*projected, m)[0] != projected[-1].end
    used.clear()
    try:
        resolve(projected, flip=True)
    except Unresolved:
        assert used == [0]
    else:
        raise AssertionError("missed the component-loss comparison")
    print("Lost component, bad middle record and diagnostic caught before second ticket")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the fault and reserve checks")
    votes()
    histories()
    prefix()
