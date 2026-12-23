"""Six replacements preserving four power sums of thirteen equally spaced terms.

Run with assertions enabled on one thread from the project directory.
    /usr/bin/time -l nice -n 19 python3 -B prime_thirteen_exchanges_four.py --list

A shape is (p, removed, inserted). Removed rows are numbered 0 through 12.
Inserted positions are integer numerators in row units of 1/p, relative
to row 0. A window starting at a with step D realizes them as a + y*D/p.
For integer replacements the common reduced denominator p divides D.
We allow signed positions beyond both endpoints. The optional --list
writes the prime-denominator shapes in this order, one per line.
"""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, product
from math import comb, gcd, isqrt
from sys import stderr

from prime_thirteen_directions import windows
from prime_thirteen_holdout_check import prime
from structure import primes_through


ROWS = range(13)
DENOMINATORS = primes_through(43)


def moments(values):
    return tuple(sum(x**k for x in values) for k in range(1, 5))


def fifth_change(shape):
    p, removed, inserted = shape
    return sum(y**5 for y in inserted) - sum((p*x)**5 for x in removed)


def valid(shape):
    p, removed, inserted = shape
    return (p > 0 and len(removed) == len(inserted) == 6
            and len(set(removed)) == len(set(inserted)) == 6
            and set(removed) <= set(ROWS)
            and not set(inserted).intersection(p*x for x in ROWS)
            and gcd(p, *inserted) == 1
            and moments(inserted) == moments(tuple(p*x for x in removed)))


def radius(p):
    """Bound each new position in numerator units from the *middle* row.

    The full set of thirteen, including its seven unchanged terms, has
    centered sums 0, 182, 0, 4550. The columns 1,t,t²−14 are orthogonal
    with squared norms 13,182,2002. Each row of the normalized columns
    has squared length at most 1 by orthogonal projection. Equivalently
    t⁴−17t²−1652 ≤ 0. Substitute t=y/p and solve for y² over the integers.
    """
    bound = isqrt((17*p*p + isqrt(6897*p**4)) // 2)
    assert bound**4 <= 17*(bound*p)**2 + 1652*p**4
    assert (bound+1)**4 > 17*((bound+1)*p)**2 + 1652*p**4
    return bound


def small_obstructions():
    # Each kth power sum of the six centered numerators is divisible by p^k.
    # For 2 and 3 count nonzero residues, modulo 16 and 9 respectively.
    assert all(y**4 % 16 == (y % 2 != 0) for y in range(16))
    assert all((2*y*y-y**4) % 9 == (y % 3 != 0) for y in range(9))
    # At 5 a primitive tuple contains one zero and five copies of a.
    possible = {r for r in combinations_with_replacement(range(5), 6)
                if any(r) and all(s % 5 == 0 for s in moments(r))}
    assert possible == {(0,) + (a,)*5 for a in range(1, 5)}
    for a in range(1, 5):
        # The derivative of 3ay²−2y³ vanishes at both occupied residues.
        # Its sum would be 5a³ instead of 0 modulo 25.
        for y in range(25):
            if y % 5 in (0, a):
                assert (3*a*y*y-2*y**3) % 25 == (y % 5)**3 % 25
        assert 5*a**3 % 25
    # For denominator one only two integers lie inside the bound off the line.
    assert radius(1) == 7


def profiles(p):
    """All primitive multiset roots of X^6 + aX + b over the field at p."""
    if p <= 5:
        return
    # Newton's identities force the missing coefficients at degrees 2 to 5.
    # A nonzero root is at most double since 30r^4 is nonzero. A repeated
    # zero requires a=b=0, the nonprimitive profile.
    for a in range(p):
        by_constant = defaultdict(list)
        for r in range(p):
            b = -(r**6 + a*r) % p
            if a == b == 0:
                continue
            by_constant[b].append(r)
            if (6*r**5 + a) % p == 0:
                by_constant[b].append(r)
        for residues in by_constant.values():
            if len(residues) == 6:
                assert all(s % p == 0 for s in moments(residues))
                yield tuple(residues)


def triples(residues, choices, powers):
    """Visit in residue order, breaking ties by increasing integer value."""
    for x, y, z in product(*(choices[r] for r in residues)):
        if residues[0] == residues[1] and x >= y:
            continue
        if residues[1] == residues[2] and y >= z:
            continue
        sums = tuple(a+b+c for a, b, c in zip(powers[x], powers[y], powers[z], strict=True))
        yield (x, y, z), sums


def exchanges(p, counts=None):
    """Return every exact exchange of six positions with reduced prime denominator p."""
    assert p in DENOMINATORS
    if counts is None:
        counts = Counter()
    targets = defaultdict(list)
    for removed in combinations(ROWS, 6):
        targets[moments(tuple((x-6)*p for x in removed))].append(removed)
    limit = radius(p)
    choices = defaultdict(list)
    powers = {}
    for y in range(-limit, limit+1):
        if y % p or abs(y) > 6*p:
            choices[y % p].append(y)
            powers[y] = (y, y*y, y**3, y**4)

    found = []
    for residues in profiles(p):
        counts["profiles"] += 1
        # The first moment modulo p is automatic from the residue profile.
        # Join on divisibility of powers two through four, then all exact sums.
        left = defaultdict(list)
        for points, sums in triples(residues[:3], choices, powers):
            counts["halves"] += 1
            key = sums[1] % p**2, sums[2] % p**3, sums[3] % p**4
            left[key].append((points, sums))
        for right, sums in triples(residues[3:], choices, powers):
            counts["halves"] += 1
            need = -sums[1] % p**2, -sums[2] % p**3, -sums[3] % p**4
            for points, partial in left.get(need, ()):
                if residues[2] == residues[3] and points[-1] >= right[0]:
                    continue
                counts["lifts"] += 1
                total = tuple(a+b for a, b in zip(sums, partial, strict=True))
                for removed in targets.get(total, ()):
                    inserted = tuple(sorted(y+6*p for y in points+right))
                    shape = p, removed, inserted
                    assert valid(shape)
                    found.append(shape)
    assert len(set(found)) == len(found)
    return sorted(found)


def pairings(rows):
    if not rows:
        yield ()
        return
    for i in range(1, len(rows)):
        for rest in pairings(rows[1:i]+rows[i+1:]):
            yield ((rows[0], rows[i]),) + rest


def pair_exchanges(counts=None):
    """All rational three-pair-sum exchanges changing the fifth sum.

    In doubled row units each old pair is c_i ± d_i. Changes Δ_i in
    squared radii satisfy ΣΔ_i=Σc_iΔ_i=0 by powers two and three.
    Three equal centers force the fifth sum too by reflection. Two
    equal centers force the third pair to stay. Otherwise Δ=λw below,
    and the fourth power sum fixes the only possible nonzero λ.
    """
    if counts is None:
        counts = Counter()
    found = set()
    for removed in combinations(ROWS, 6):
        for pairs in pairings(removed):
            counts["pairings"] += 1
            centers = tuple(i+j for i, j in pairs)
            if len(set(centers)) < 3:
                continue
            counts["distinct centers"] += 1
            radii = tuple(j-i for i, j in pairs)
            a, b, c = centers
            weights = b-c, c-a, a-b
            denominator = sum(w*w for w in weights)
            numerator = -2*sum(w*(3*t*t+d*d)
                               for w, t, d in zip(weights, centers, radii, strict=True))
            if not numerator:
                continue
            # A rational square root of an integer is an integer. Multiply
            # each new squared radius by denominator² before testing it.
            squares = [(d*denominator)**2 + numerator*w*denominator
                       for d, w in zip(radii, weights, strict=True)]
            if any(s <= 0 or isqrt(s)**2 != s for s in squares):
                continue
            counts["rational radii"] += 1
            raw = sorted(t*denominator + sign*isqrt(s)
                         for t, s in zip(centers, squares, strict=True)
                         for sign in (-1, 1))
            common = gcd(2*denominator, *raw)
            shape = 2*denominator//common, removed, tuple(y//common for y in raw)
            if valid(shape) and fifth_change(shape):
                found.add(shape)
    assert counts["pairings"] == comb(13, 6)*15
    return sorted(found)


def placements():
    removed = (0, 1, 2, 4, 7, 8)
    inserted = (1, 4, 20, 23, 52, 54)
    for i in range(5):
        yield 7, tuple(i+x for x in removed), tuple(7*i+y for y in inserted)
        yield 7, tuple(i+8-x for x in reversed(removed)), tuple(7*(i+8)-y for y in reversed(inserted))


def instantiate(first, step, shape):
    p, removed, inserted = shape
    assert step % p == 0
    old = tuple(first+step*i for i in removed)
    new = tuple(first+(step//p)*y for y in inserted)
    assert moments(old) == moments(new)
    difference = sum(x**5 for x in new) - sum(x**5 for x in old)
    assert difference == (step//p)**5 * fifth_change(shape)
    return old, new


def controls(all_shapes):
    # Known six-prime swap around row 10. Check all five powers and all
    # thirteen primes after the replacement in ordinary integer units.
    known = 13, (6, 7, 8, 10, 11, 12), (80, 86, 111, 123, 148, 154)
    assert known in all_shapes and fifth_change(known) == 0
    first, step = 17_746_277, 6_726_720
    old, new = instantiate(first, step, known)
    line = {first+step*i for i in ROWS}
    changed = (line - set(old)) | set(new)
    assert len(changed) == 13 and all(map(prime, line | changed))
    assert moments(line) == moments(changed)
    assert sum(x**5 for x in line) == sum(x**5 for x in changed)
    assert sum(x**6 for x in line) != sum(x**6 for x in changed)
    _, bad = instantiate(14_933_623, 30_030, known)
    assert [x for x in bad if not prime(x)] == [15_118_423, 15_275_503]
    # A change that preserves the first sum and breaks the second.
    p, removed, inserted = next(placements())
    damaged = (inserted[0]+1, inserted[1]-1, *inserted[2:])
    assert sum(damaged) == sum(inserted) and not valid((p, removed, damaged))
    assert (p, removed, damaged) not in all_shapes
    print("Controls passed: five-power prime exchange, composite inserts, damaged pair", file=stderr)


def check_windows(shapes):
    lines = list(windows())
    assert len(lines) == 596
    assert shapes == sorted(placements())
    for shape in shapes:
        assert abs(fifth_change(shape)) == 1_965_600
        assert {y % 7 for y in shape[2]} == set(range(1, 7))
    trials = [Counter(), Counter()]
    misses = []
    for first, step in lines:
        assert all(prime(first+i*step) for i in ROWS)
        eligible = step % 49 == 0
        for shape in shapes:
            old, new = instantiate(first, step, shape)
            assert len(set(old+new)) == 12 and min(new) > 7
            # If D/7 is a unit mod 7, exactly one insert is divisible by 7.
            assert sum(x % 7 == 0 for x in new) == (not eligible)
            composites = [n for n in new if not prime(n)]
            trials[eligible][6-len(composites)] += 1
            if len(composites) == 1:
                n, = composites
                factor = next(d for d in range(2, isqrt(n)+1) if n % d == 0)
                misses.append((factor, first, step, shape[1], new, n))
    for name, counts in zip(("7 divides one insert", "49 divides step"), trials, strict=True):
        print(name, "windows", sum(counts.values())//10, "0..6 primes",
              *(counts[j] for j in range(7)), file=stderr)
        assert counts[6] == 0
    assert sum(trials[1].values()) == 780 and trials[1][5] == 5
    print("All five-prime misses", len(misses), "distinct inserts",
          len({new for _, _, _, _, new, _ in misses}), file=stderr)
    for factor, first, step, removed, new, n in sorted(misses, reverse=True):
        if factor > 7:
            print("Near miss", first, step, "removed rows", removed, "inserted", new,
                  n, "=", factor, "*", n//factor, file=stderr)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--list", action="store_true", help="Print p, six removed rows, six numerators")
    args = parser.parse_args()
    small_obstructions()
    all_shapes = []
    total = Counter()
    print("p bound profiles halves lifts four_or_more four_only", file=stderr)
    for p in DENOMINATORS:
        counts = Counter()
        found = exchanges(p, counts)
        print(p, radius(p), counts["profiles"], counts["halves"], counts["lifts"],
              len(found), sum(fifth_change(shape) != 0 for shape in found), file=stderr)
        all_shapes.extend(found)
        total.update(counts)
    print("Total", dict(total), "four or more powers", len(all_shapes), file=stderr)
    controls(all_shapes)
    four_only = [shape for shape in all_shapes if fifth_change(shape)]
    counts = Counter()
    assert pair_exchanges(counts) == four_only
    print("Three pair sums", dict(counts), "four only", len(four_only), file=stderr)
    check_windows(four_only)
    if args.list:
        for p, removed, inserted in all_shapes:
            print(p, *removed, *inserted)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
