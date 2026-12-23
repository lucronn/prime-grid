"""Independent prime-position join for nonprime prime powers on the recorded lines.

Run python -B prime_thirteen_exchanges_powers_check.py in the project's FLINT/GMP
environment. Standard output uses the same hit format as the prime-denominator join.
"""

from collections import Counter, defaultdict
from itertools import product
from sys import stderr

from flint import fmpz
from gmpy2 import is_prime

from prime_thirteen_directions import windows
from prime_thirteen_exchanges_four import fifth_change, moments, small_obstructions, valid
from prime_thirteen_exchanges_grid import check_hit, halves, norm_reference, targets
from prime_thirteen_moments import prime


def field_profiles(p):
    """All primitive split X^6 + aX + b modulo p, including multiplicities."""
    assert p > 5
    for a, b in product(range(p), repeat=2):
        if a == b == 0:
            continue
        roots = tuple(r for r in range(p) if (r**6 + a*r + b) % p == 0)
        # A zero root is simple unless a=b=0. At every nonzero root
        # the second derivative is a unit, so multiplicity is at most two.
        slopes = tuple((6*r**5 + a) % p for r in roots)
        if len(roots) + slopes.count(0) == 6:
            # Checked here for the actual list of primes, not assumed in general.
            assert len(roots) == 6
            yield a, b, roots


def lift(p, limit, modulus, a, b, roots):
    """Lift the two free coefficients by one digit, then solve each root separately."""
    if modulus == limit:
        assert all(s % limit == 0 for s in moments(roots))
        yield roots
        return
    assert limit % (p*modulus) == 0
    residual = tuple((r**6 + a*r + b)//modulus for r in roots)
    inverse = tuple(pow(-6*r**5-a, -1, p) for r in roots)
    for i, j in product(range(p), repeat=2):
        digits = ((s + i*r + j)*u % p for s, r, u in zip(residual, roots, inverse, strict=True))
        new = tuple(r + modulus*d for r, d in zip(roots, digits, strict=True))
        yield from lift(p, limit, modulus*p, a+i*modulus, b+j*modulus, new)


def positions(first, step, q, counts, admitted=()):
    """Use the fourth sum alone as a deliberately loose radius check."""
    assert step % q == 0 and 4550 < 9**4
    choices = [[] for _ in range(q)]
    for y in range(1-9*q, 9*q):
        if y % q == 0 and abs(y) <= 6*q:
            continue
        value = first + 6*step + y*(step//q)
        certified = prime(value)
        assert certified == (value >= 2 and is_prime(value))
        if certified or value in admitted:
            choices[y % q].append((y, y*y, y**3, y**4))
    counts["positions"] += 18*q-14
    counts["eligible"] += sum(map(len, choices))
    return choices


def search(q, patterns, choices, old, counts):
    moduli = q*q, q**3, q**4
    for pat in patterns:
        if any(not choices[r] for r in pat):
            continue
        counts["fillable"] += 1
        # Every profile here has six distinct residues. Balance the two products.
        a, b, c, d, e, f = sorted(pat, key=lambda r: len(choices[r]))
        left = defaultdict(list)
        for key, triple in halves((a, d, f), choices, moduli, 1):
            left[key].append(triple)
        for key, triple in halves((b, c, e), choices, moduli, -1):
            for partial in left.get(key, ()):
                counts["joins"] += 1
                points = partial + triple
                powers = moments(points)
                scales = q, *moduli
                assert all(s % t == 0 for s, t in zip(powers, scales, strict=True))
                target = tuple(s//t for s, t in zip(powers, scales, strict=True))
                for removed in old.get(target, ()):
                    inserted = tuple(sorted(y+6*q for y in points))
                    shape = q, removed, inserted
                    assert valid(shape)
                    yield shape
        counts["halves"] += (len(choices[a])*len(choices[d])*len(choices[f])
                             + len(choices[b])*len(choices[c])*len(choices[e]))


def controls(patterns, old):
    # A true third-digit swap, admitted by hand only for this test.
    first, step, q = 57_689, 11_771_760, 343
    inserted = (23, 272, 780, 1278, 1786, 2035)
    removed = (0, 1, 2, 4, 5, 6)
    planted = q, removed, inserted
    assert valid(planted) and not fifth_change(planted)
    bad = [first + y*(step//q) for y in inserted if not prime(first + y*(step//q))]
    assert bad
    for accepted in (bad[:-1], bad):
        choices = positions(first, step, q, Counter(), accepted)
        hits = set(search(q, patterns, choices, old, Counter()))
        assert (planted in hits) == (accepted == bad)
    damaged = (24, 271, *inserted[2:])
    assert sum(damaged) == sum(inserted) and not valid((q, removed, damaged))


def main():
    lines = list(windows())
    assert len(lines) == len(set(lines)) == 596
    small_obstructions()
    eligible = defaultdict(list)
    for first, step in lines:
        assert all(prime(first + row*step) for row in range(13))
        for prime_factor, exponent in fmpz(step).factor():
            p = int(prime_factor)
            if p > 5:
                for degree in range(2, int(exponent)+1):
                    eligible[p**degree, p].append((first, step))

    old = targets()
    found = []
    total = Counter()
    denominators = set()
    for (q, p), panel in sorted(eligible.items()):
        base = list(field_profiles(p))
        patterns = [roots for args in base for roots in lift(p, q, p, *args)]
        assert len(set(patterns)) == len(patterns) == len(base)*(q//p)**2
        counts = Counter(windows=len(panel), profiles=len(patterns))
        if patterns:
            denominators.add(q)
            if q == 343:
                controls(patterns, old)
            for first, step in panel:
                choices = positions(first, step, q, counts)
                for shape in search(q, patterns, choices, old, counts):
                    found.append((first, step, *shape))
                    counts["hits"] += 1
        total.update(counts)
        print(q, dict(counts), file=stderr)
    assert denominators == {49, 121, 169, 343, 361, 1331, 2197}
    hits = set(found)
    assert len(hits) == len(found)
    known = {hit for hit in norm_reference(lines) if hit[2] in denominators}
    assert known <= hits
    for hit in sorted(hits):
        check_hit(hit)
        first, step, q, removed, inserted = hit
        print(first, step, q, *removed, *inserted)
    print("Total", dict(total), file=stderr)
    four_only = {hit for hit in hits if fifth_change(hit[2:])}
    assert hits - four_only == known
    print("Known, four only", len(known), len(four_only), file=stderr)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
