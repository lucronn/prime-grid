"""Recheck four- and five-product outliers using original cofactors and modular lines."""

from itertools import combinations, product
from math import gcd, isqrt, prod


M = 1 << 18
OUTPUTS = [1+2*M*t for t in (2105, 2102, 2097, 2090, 2084, 2081)]
INPUTS = [1+2*M*t for t in (2070, 2067, 2049, 2015, 2010)]
V = prod(OUTPUTS)


def forms():
    return [row for row in product(range(-2, 3), repeat=5)
            if row > (0,)*5 and gcd(*row) == 1 and sum(map(abs, row)) <= 3]


def quotient(axis, word, p):
    """Canonical point after removing one vector in projective space."""
    i = next(i for i, x in enumerate(axis) if x)
    reduced = [(x*axis[i]-word[i]*a) % p for x, a in zip(word, axis, strict=True)]
    a = next((x for x in reduced if x), None)
    if a is None:
        return None
    norm = pow(a, -1, p)
    return tuple(x*norm % p for x in reduced)


def at_most_three(words, target, p):
    # A single row or pair may already suffice in the original space.
    images = [quotient(target, word, p) for word in words]
    if None in images or len(images) != len(set(images)):
        return True
    # A dependent triple after projection only counts if independent before.
    for i, anchor in enumerate(images):
        lines = {}
        for j in range(i+1, len(images)):
            line = quotient(anchor, images[j], p)
            if line in lines:
                other = words[lines[line]]
                if quotient(words[i], other, p) != quotient(words[i], words[j], p):
                    return True
            lines[line] = j
    return False


def targets(scales, pivot, field):
    p = INPUTS[field]
    head = V//OUTPUTS[pivot]
    target = [l*((head-V//q)//M)*pow(head, -1, p) % p
              for i, (q, l) in enumerate(zip(OUTPUTS, scales, strict=True)) if i != pivot]
    for index, sign in [(0, 0), *product(range(5), (1, -1))]:
        rest = target.copy()
        rest[index] = (rest[index]-sign) % p
        yield rest


def four_products(words, scales, pivot, field):
    return any(at_most_three(words, rest, INPUTS[field])
               for rest in targets(scales, pivot, field))


def annihilators(target, p):
    """All primitive integer normals of norm at most 25, up to sign."""
    left, right, a, b, c = target
    pairs = {}
    for x, y in product(range(-25, 26), repeat=2):
        if x*x+y*y <= 625:
            pairs.setdefault((left*x+right*y) % p, []).append((x, y))
    for z, u in product(range(-25, 26), repeat=2):
        remaining = 625-z*z-u*u
        if remaining < 0:
            continue
        last = isqrt(remaining)
        offset = -z*a-u*b
        for v in range(-last, last+1):
            for x, y in pairs.get((offset-v*c) % p, ()):
                h = x, y, z, u, v
                if h > (0,)*5 and x*x+y*y+v*v <= remaining and gcd(*h) == 1:
                    yield h


def kernel_rank(normal, words, p):
    pivots = {}
    for word in words:
        if sum(a*b for a, b in zip(word, normal, strict=True)):
            continue
        row = list(word)
        for i, base in pivots.items():
            row = [(x-row[i]*y) % p for x, y in zip(row, base, strict=True)]
        if any(row):
            i = next(i for i, x in enumerate(row) if x)
            inv = pow(row[i], -1, p)
            pivots[i] = [inv*x % p for x in row]
    return len(pivots)


def check_seventh_cut(words):
    # Four independent tail words have a nonzero vector of signed minors.
    # Its norm is at most (sqrt(5))^4. Extensions by unit words cover
    # lower ranks too. The 2015 row must save one for a seventh cut.
    p = INPUTS[3]
    assert kernel_rank((0, 0, 0, 1, 1), words, p) == 4
    for scales in ((19, 16, 9, 2, 1, 1), (19, 16, 9, 2, 17, 11)):
        hits = [h for pivot in range(6) for rest in targets(scales, pivot, 3)
                for h in annihilators(rest, p)]
        ranks = [kernel_rank(h, words, p) for h in set(hits)]
        print("Row 2015, scales, hits, distinct, max rank", scales, len(hits), len(ranks), max(ranks))
        assert max(ranks) < 4


def preparations(words, field, cuts):
    """Cover every position where the selected normal excludes a unit input."""
    p = INPUTS[field]
    scales = (19, 16, 9, 2, 1, 1)
    covers = set()
    for pivot in range(6):
        normals = set()
        for i, rest in enumerate(targets(scales, pivot, field)):
            for h in annihilators(rest, p):
                if kernel_rank(h, words, p) == 4:
                    # The leading coefficient of the full normal is zero.
                    assert i == 0 or h[(i-1)//2] == 0
                    normals.add(h)
        for selected in combinations(normals, cuts):
            need = [i for i in range(5) if any(h[i] for h in selected)]
            candidates = [w for w in words if all(sum(x*y for x, y in zip(w, h, strict=True)) == 0 for h in selected)]
            sets = [frozenset(w[:pivot]+(0,)+w[pivot:] for w in candidates if w[i]) for i in need]
            if all(sets):
                covers.add(tuple(sets))
    return covers


def check_preparations(words):
    # Keep inclusion-minimal sets of at most three globally prepared forms.
    choices = {frozenset()}
    for field, cuts in ((0, 2), (4, 1), (2, 1), (1, 2)):
        found = set()
        for needs in preparations(words, field, cuts):
            partial = choices
            for cover in needs:
                partial = {prev | {form} for prev in partial for form in cover if len(prev | {form}) <= 3}
            found.update(partial)
        choices = {s for s in found if not any(t<s for t in found)}
        print("Field index, minimal covers of size at most three", field, len(choices))
    assert not choices


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    words = forms()
    assert len(words) == 105
    assert four_products(words, (5, 4, 9, 10, 5, 11), 4, 0)
    for x, y in product((8, 16), (2, 4)):
        for h, f in ((0, 0), (0, 2), (2, 0), (3, 0), (4, 0)):
            assert not four_products(words, (15, x, 9, 15, 5, y), h, f)
    print("Four projected outliers x five pivot/field pairs rejected")
    check_seventh_cut(words)
    check_preparations(words)
