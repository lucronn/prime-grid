"""How well the two cube-sum tests transfer across the recorded progressions."""

from collections import Counter, defaultdict
from csv import DictReader
from math import gcd
from pathlib import Path

from prime_thirteen_minimum_check import LINE, prime


def runs():
    with Path(__file__).with_name("prime_thirteen.csv").open() as source:
        for entry in DictReader(source):
            length, first, step, last = map(int, entry.values())
            assert first > 13 and step % 30030 == 0
            full = tuple(first+i*step for i in range(length))
            assert full[-1] == last and all(map(prime, full))
            yield [full[i:i+13] for i in range(length-12)]


def signatures():
    """Group subsets once by the signed row moments about row seven."""
    totals = [(0, 0, 0, 0)]
    for i in range(-6, 7):
        totals.extend([(n+1, x+i, y+i*i, z+i**3) for n,x,y,z in totals])
    unique = {}
    for mask, exact in enumerate(totals):
        other = unique.setdefault(exact, mask)
        assert (mask ^ other) & 64 == 0
    assert len(unique) == 8128
    return [(mask, *key) for key,mask in unique.items()]


def signed(values):
    differences = [0]
    for x in values:
        differences.extend([value+term for value in differences for term in (x**3, -x**3)])
    assert len(differences) == 729
    return differences


def check(line, classes, moduli):
    c, d = line[6], line[1]-line[0]
    a, b, e, f = c**3, 3*c*c*d, 3*c*d*d, d**3
    exact = [(mask, a*n+b*x+e*y+f*z) for mask,n,x,y,z in classes]
    left, right = signed(line[:6]), signed(line[7:])
    totals = [0]
    for p in line:
        totals += [t+p**3 for t in totals]
    assert all(totals[mask] == v for mask,v in exact)
    for m in moduli:
        off = {v % m for mask,v in exact if not mask & 64}
        on = {v % m for mask,v in exact if mask & 64}
        center_ok = off.isdisjoint(on)
        all_ok = center_ok and len(off)+len(on) == len(classes)
        assert all_ok == (len({t % m for t in totals}) == 8128)
        residues = {v % m for v in left}
        assert center_ok == all((-c**3-v) % m not in residues for v in right)
        yield m, center_ok, all_ok


def failure(line, m):
    def rows(mask):
        return [i+1 for i in range(13) if mask & (1 << i)]

    totals = [0]
    for p in line:
        totals += [v + p**3 for v in totals]
    seen = {}
    for mask, total in enumerate(totals):
        residue = total % m
        prior = seen.setdefault(residue, mask)
        if (prior ^ mask) & 64:
            return rows(prior), rows(mask), residue
    raise AssertionError("missing center conflict")


def main():
    classes = signatures()
    moduli = (10**5, 10**6, 10**7, 23035, 91653)
    counts = defaultdict(Counter)
    panels = list(runs())
    assert len(panels) == 494 and sum(map(len, panels)) == 596
    outcomes = {}
    failures = []
    for panel in panels:
        run = defaultdict(list)
        for line in panel:
            assert line not in outcomes
            outcomes[line] = {}
            for m, center, all_three in check(line, classes, moduli):
                counts[m]["windows"] += center
                counts[m]["all three"] += all_three
                run[m].append((center, all_three))
                outcomes[line][m] = (center, all_three)
                if m == 10**6 and not center:
                    failures.append(line)
        for m in moduli:
            for index, name in enumerate(("center", "three")):
                passed = [entry[index] for entry in run[m]]
                counts[m][name+" any"] += any(passed)
                counts[m][name+" every"] += all(passed)
    assert set(outcomes) and LINE in outcomes
    for m in moduli:
        print(m, dict(counts[m]), "saved", outcomes[LINE][m])
    for line in sorted(failures, key=lambda v:(v[1]-v[0],v[0]))[:2]:
        print("Failure", line[0], line[1]-line[0], failure(line, 10**6))
    paired = defaultdict(list)
    divisibility = Counter()
    # (1,7,10) and (2,5,11) agree through squares. Their cubed row
    # indices differ by 120, forcing a conflict for every step in 50Z.
    for line, results in outcomes.items():
        d = line[1]-line[0]
        center = results[10**6][0]
        paired[d].append((line[0], center))
        divisibility[gcd(d//30030, 10), center] += 1
        delta = sum(line[i-1]**3 for i in (2,5,11))-sum(line[i-1]**3 for i in (1,7,10))
        assert delta == 120*d**3
        if d % 50 == 0:
            assert delta % 10**6 == 0 and not center
    print("gcd of step multiplier with 10, passes", sorted(divisibility.items()))
    for step, records in sorted(paired.items()):
        passed = [a for a,ok in records if ok]
        failed = [a for a,ok in records if not ok]
        if passed and failed:
            print("Same step", step, "passes", min(passed), "fails", min(failed))
            line = tuple(min(failed)+step*i for i in range(13))
            print("Witness", failure(line, 10**6))
            break


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the independent checks")
    main()
