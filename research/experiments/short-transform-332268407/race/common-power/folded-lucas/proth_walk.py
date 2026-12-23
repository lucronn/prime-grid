"""Walk on arbitrary Proth residues, with independent small exact controls."""
from collections import Counter
from itertools import product
from math import gcd, prod

from proth_twist import factor, legendre


def reference(p, h, z):
    """Ideal prime-only control. This long modular power is the unresolved expense."""
    assert 0 < z < p and (p-1) % (2 << h) == 0
    return 1 if pow(z, (p-1) >> (h+1), p) % 2 == 0 else -1


def tag(n, s):
    """For controls only, allow composite twist units and use their full factorization."""
    return prod(legendre(s, q)**e for q, e in factor(n).items())


def walk(n, h, start, twists, predict, initial):
    """The predictor sees just the modulus, depth, and current label."""
    z = start
    assert 0 < z < n and initial in (-1, 1)
    out = [initial*predict(n, h, z)]
    for s, symbol in twists:
        z = pow(s, 1 << h, n)*z % n
        initial *= symbol
        out.append(initial*predict(n, h, z))
    return tuple(out)


def twist_counts(n):
    # Mixture 7/8 uniform on units plus 1/8 at one.
    units = [s for s in range(1, n) if gcd(s, n) == 1]
    counts = Counter({(s, tag(n, s)): 7 for s in units})
    counts[1, 1] += len(units)
    return counts


def transitions(n, h, counts):
    steps = {}
    for z in range(1, n):
        row = Counter()
        for (s, symbol), amount in counts.items():
            new = pow(s, 1 << h, n)*z % n
            row[new, symbol] += amount
        steps[z] = row
    return steps


def distribution(n, rows, table, start_set, length, initial):
    """Exact tag-word law. Keep orientation bit and vertex on the forward pass."""
    active = Counter((z, sign, ()) for z in start_set for sign in initial)
    for _ in range(length-1):
        later = Counter()
        for (z, sign, word), count in active.items():
            new_word = word + (sign*table[z],)
            for (y, symbol), weight in rows[z].items():
                later[y, sign*symbol, new_word] += count*weight
        active = later
    words = Counter()
    for (z, sign, word), count in active.items():
        words[word+(sign*table[z],)] += count
    return words


def direct_check():
    n, h = 13, 1
    counts = twist_counts(n)
    rows = transitions(n, h, counts)
    total = 0
    for noisy in (False, True):
        def rule(p, depth, z):
            return reference(p, depth, z)*(-1 if noisy and z % 3 == 0 else 1)

        literal = Counter()
        for z, sign, first, second in product(rows, (-1, 1), counts, counts):
            word = walk(n, h, z, [first, second], rule, sign)
            literal[word] += counts[first]*counts[second]
            total += 1
        table = {z: rule(n, h, z) for z in rows}
        assert distribution(n, rows, table, rows, 3, (-1, 1)) == literal
        if not noisy:
            assert set(literal) == {(-1,)*3, (1,)*3}
    return total


def prime_check(p, h, length):
    counts = twist_counts(p)
    rows = transitions(p, h, counts)
    remaining = set(rows)
    ideal = {z: reference(p, h, z) for z in rows}
    checks = cosets = 0
    while remaining:
        z0 = min(remaining)
        group = {z for z, _ in rows[z0]}
        remaining.difference_update(group)
        assert len(group)*(1 << h) == p-1
        cosets += 1
        for error in (0, 1, 2):
            table = {z: ideal[z]*(-1 if z % 4 < error else 1) for z in group}
            matches = sum(ideal[z] == table[z] for z in group)
            # Choose the initial random sign conditionally to align the reference.
            pieces = Counter()
            for sign in (-1, 1):
                starts = [z for z in group if ideal[z] == sign]
                pieces += distribution(p, rows, table, starts, length, (sign,))
            total = len(group)*sum(counts.values())**(length-1)
            assert sum(pieces.values()) == total
            for word in product((-1, 1), repeat=length):
                good = word.count(1)
                numerator = ((8*matches+len(group))**good *
                             (8*(len(group)-matches)+len(group))**(length-good))
                assert pieces[word]*(8*len(group))**length <= total*numerator
                checks += 1
    return cosets, checks


def composite_check(n, h, length):
    counts = twist_counts(n)
    rows = transitions(n, h, counts)
    split = factor(n)
    bad = [q for q, e in split.items() if e % 2 and (q-1) % (2 << h)]
    start = list(rows)
    total = 2*len(start)*sum(counts.values())**(length-1)
    if bad:
        # Verify the cancellation on every orbit by aggregating the uniform part.
        for z in rows:
            for y, symbol in rows[z]:
                mass = rows[z][y, symbol]
                if (z, 1) == (y, symbol):
                    mass -= sum(counts.values())//8
                other = rows[z][y, -symbol]
                if (z, 1) == (y, -symbol):
                    other -= sum(counts.values())//8
                assert mass == other
        checks = 0
        for salt in range(4):
            table = {z: 1-2*(((z*z+salt*z) ^ (z >> salt)).bit_count() % 2) for z in rows}
            words = distribution(n, rows, table, start, length, (-1, 1))
            assert sum(words.values()) == total
            for word in product((-1, 1), repeat=length):
                assert words[word]*2**length*8**(length-1) <= total*9**(length-1)
                checks += 1
        return checks, 0

    # On units the hidden sign is well-defined even on these exceptional composites.
    forced = {}
    for t in rows:
        if gcd(t, n) == 1:
            label = pow(t, 1 << h, n)
            assert forced.setdefault(label, tag(n, t)) == tag(n, t)
    table = {}
    for z in rows:
        if gcd(z, n) != 1 or z in table:
            continue
        for label, answer in forced.items():
            table[z*label % n] = answer
    units = list(table)
    words = distribution(n, rows, table, units, length, (-1, 1))
    assert set(words) == {(-1,)*length, (1,)*length}
    return 0, len(units)


def main():
    if not __debug__:
        raise SystemExit("use assertions")
    print("independent two-step paths", direct_check())
    primes = [(13, 1), (17, 1), (17, 3), (41, 2), (97, 4)]
    print("prime cosets and words", [sum(v) for v in zip(
        *(prime_check(n, h, 5) for n, h in primes))])
    cases = [(21, 1), (33, 2), (65, 1), (65, 2), (85, 1), (245, 1), (105, 2)]
    for n, h in cases:
        assert (n-1) % (2 << h) == 0
        print("composite", n, h, composite_check(n, h, 5))


if __name__ == "__main__":
    main()
