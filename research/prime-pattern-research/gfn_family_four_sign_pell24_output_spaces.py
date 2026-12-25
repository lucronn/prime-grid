"""Exact linear tests for three short Pell tail words, including paired slots.

Run with Python 3.10+ and assertions enabled alongside the shared-types checker.
Each of five residual coordinates is nonzero after subtracting the leading
form. A smaller admissible rank extends to three by adjoining unit words.

incidence() returns the fixed-slot table and the adaptive first-filter set.
The table maps a primitive normal on slots 1..4 to its possible second
normals on 0..4. Both must vanish modulo p on
the same shifted residual. A second normal with nonzero entry 0 determines
the missing value. Otherwise both tests concern only the four known slots.
"""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from itertools import combinations, product

from gfn_family_four_sign_pell24_output_shared_types import (
    MIN_P, PAIRS, REST, SLOTS, certificate, primitive, shape,
)


def spaces():
    """The ten complementary signed minors identify the annihilator plane."""
    words = [row for row in product(range(-2, 3), repeat=5)
             if sum(map(abs, row)) <= 3 and primitive(row) == row]
    assert len(words) == 105
    # Hadamard bounds 3x3 minors by sqrt(5)^3 < 12. Vanishing and
    # proportionality of two lists of minors agree over Q and each field.
    assert max(sum(x*x for x in w) for w in words) == 5
    assert 2*12**2 < MIN_P
    result = set()
    for x, y, z in combinations(words, 3):
        if any(not (x[i] or y[i] or z[i]) for i in SLOTS):
            continue
        minors = []
        for (i, j), (a, b, c) in zip(PAIRS, REST, strict=True):
            det = (x[a]*(y[b]*z[c]-y[c]*z[b])
                   +x[b]*(y[c]*z[a]-y[a]*z[c])
                   +x[c]*(y[a]*z[b]-y[b]*z[a]))
            minors.append(-det if (i+j) % 2 else det)
        if any(minors):
            result.add(primitive(minors))
    assert len(result) == 28_100
    return result


def incidence():
    """Project away slot 0, keeping independent certificates for every fiber."""
    assert PAIRS[:4] == ((0, 1), (0, 2), (0, 3), (0, 4))
    table = defaultdict(list)
    adaptive = set()
    paired = Counter()
    for key in sorted(spaces()):
        a, b = certificate(key)
        # Without a predetermined missing slot, use a shortest normal.
        # When two 122 normals are shortest, prefer one touching slot 0.
        if shape(a) == (1, 2, 2):
            assert shape(b) == shape(a) and (a[0] or b[0])
            if not a[0]:
                a, b = b, a
        adaptive.add(a)

        # The first four complementary minors form the unique projected
        # normal if the projection has rank three. All four vanish iff
        # the slot-0 unit lies in the row space, leaving rank two.
        first = primitive(key[:4])
        if first:
            second = a if a[0] else b
            assert second[0]
        else:
            assert not a[0] and not b[0]
            first, second = a[1:], b
        # Rebuild the full plane. This checks independence as well as
        # exact equivalence of the two tests to the original row space.
        x = (0, *first)
        assert primitive([x[i]*second[j]-x[j]*second[i] for i, j in PAIRS]) == key
        table[first].append(second)
        paired[len(shape(a)) == 2, bool(second[0])] += 1

    assert paired == {(True, True): 13_816, (True, False): 364,
                      (False, True): 13_872, (False, False): 48}
    assert Counter(map(shape, adaptive)) == {
        (1, 1): 20, (1, 2): 40, (1, 1, 1): 40, (1, 1, 2): 120,
        (1, 2, 2): 72, (1, 1, 1, 1): 40,
    }
    return dict(table), adaptive


def report(table, adaptive):
    fixed = {first: sum(bool(n[0]) for n in row) for first, row in table.items()}
    free = [(first, n[1:]) for first, row in table.items() for n in row if not n[0]]
    # Each rank-three projection has only one normal direction. Every
    # table key occurs as such a direction, so reordering the rank-two
    # tests cannot reduce the full list for fixed slot 0.
    assert min(fixed.values()) > 0
    assert len(fixed) == 1036 and sum(fixed.values()) == 27_688
    assert Counter(len(shape(n)) for n in fixed) == {2: 36, 3: 304, 4: 696}
    assert max(max(shape(n)) for n in fixed) == 4
    assert len(free) == 412 and all(b in fixed for a, b in free)
    assert Counter(map(shape, {a for a, b in free})) == {(1, 1): 12, (1, 2): 12, (1, 1, 1): 12}

    total = sum(fixed.values())+len(free)
    print("Rank-three spaces, one projected test, two projected tests", total, sum(fixed.values()), len(free))
    print("Fixed omitted slot, shape / normal count / spaces per normal")
    types = Counter((shape(n), count) for n, count in fixed.items())
    for (kind, count), number in sorted(types.items(), key=lambda item: (len(item[0][0]), item[0])):
        print("".join(map(str, kind)), number, count)
    print("Free slot, ordered test shapes and multiplicities")
    for pair, count in sorted(Counter((shape(a), shape(b)) for a, b in free).items()):
        print(*pair, count)
    print("Distinct first normals, fixed slot / free cases only / adaptive slot",
          len(fixed), len({a for a, b in free}), len(adaptive))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable exact checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--table", action="store_true", help="emit the two normals for output_join --control")
    args = parser.parse_args()
    table, adaptive = incidence()
    if args.table:
        for first, seconds in table.items():
            for second in seconds:
                print(*first, *second)
    else:
        report(table, adaptive)
