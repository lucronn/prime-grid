"""Find the fewest neighbors forcing distinct prime frames to be disjoint."""

from itertools import product

from prime_thirteen_compatibility import GRID, STEP, cells, original, residues
from prime_thirteen_repeats import LINE, certificate
from structure import primes_through


AXES = tuple(product((1, -1), repeat=2))
PRIMES = primes_through(70)


def maximal(masks):
    """Keep an antichain since every subset of a feasible set is feasible."""
    result = []
    for m in sorted(set(masks), key=int.bit_count, reverse=True):
        if not any(m & n == m for n in result):
            result.append(m)
    return result


def center_collisions():
    gaps = {a - b for a in GRID for b in GRID if a >= b}
    assert len(gaps) == 313
    for gap in sorted(gaps):
        both = LINE | {gap + z for z in LINE}
        available = {p: residues(both, p) for p in PRIMES}
        if all(available.values()):
            yield gap, available


def allowed_sides(available, mask, pairs):
    """An offset pair is allowed if neither mark hits zero at the given prime."""
    # Process the most restrictive center choices first.
    restrictions = []
    for p, allowed in available.items():
        clears = [0] * p
        for i, (a, b) in enumerate(pairs):
            clears[-a % p] |= 1 << i
            clears[-b % p] |= 1 << i
        if any(clears[r] == 0 for r in allowed):
            continue
        options = maximal(mask ^ clears[r] for r in allowed)
        restrictions.append((len(options), options))
    possible = [mask]
    for _, options in sorted(restrictions):
        possible = maximal(a & b for a in possible for b in options)
    return possible


def collisions(sides):
    mappings = {(u, v): [u * (GRID[z][0] - 7) * STEP + v * GRID[z][1] for z in sides]
                for u, v in AXES}
    full = (1 << len(sides)) - 1
    fixed, any_axes = {}, {}
    for gap, available in center_collisions():
        for first, second in product(AXES, repeat=2):
            if gap == 0 and first >= second:
                continue
            pairs = [(x, gap + y) for x, y in zip(mappings[first], mappings[second], strict=True)]
            for m in allowed_sides(available, full, pairs):
                placement = (gap, first, second)
                any_axes[m] = placement
                if first == second == (1, 1):
                    fixed[m] = placement
    for table in (fixed, any_axes):
        maximal_masks = maximal(table)
        for m in maximal_masks:
            gap, first, second = table[m]
            marks = LINE | {gap + z for z in LINE}
            for i in range(len(sides)):
                if m >> i & 1:
                    marks.update((mappings[first][i], gap + mappings[second][i]))
            certificate(marks)
        yield {m: table[m] for m in maximal_masks}


def minimal_rules(sides, conflicts):
    """Each successful choice has at least one mark outside every conflict."""
    solutions = [0]
    universe = (1 << len(sides)) - 1
    for m in conflicts:
        updated = []
        for previous in solutions:
            if previous & ~m:
                updated.append(previous)
                continue
            extra = universe ^ m
            while extra:
                new_bit = extra & -extra
                updated.append(previous | new_bit)
                extra ^= new_bit
        solutions = [universe ^ x for x in maximal(universe ^ y for y in updated)]
    return solutions


def describe(sides, conflicts):
    def chosen(mask):
        return cells(z for i, z in enumerate(sides) if mask >> i & 1)

    maximum = max(map(int.bit_count, conflicts))
    biggest = [m for m in conflicts if m.bit_count() == maximum]
    print("Maximal exceptions", len(conflicts), "largest", maximum, "count", len(biggest))
    for m in biggest[:10]:
        print("Omit", chosen(~m), "placement", conflicts[m])
    rules = minimal_rules(sides, conflicts)
    minimum = min(map(int.bit_count, rules))
    best = sorted(m for m in rules if m.bit_count() == minimum)
    print("Irredundant rules", len(rules), "smallest", minimum, "count", len(best))
    print("Required in every minimum", [cells([z])[0] for i, z in enumerate(sides)
                                        if all(m >> i & 1 for m in best)])
    for m in best[:10]:
        print("Suffices", chosen(m))
    for m in rules:
        assert all(m & ~block for block in conflicts)
        for i in range(len(sides)):
            if m >> i & 1:
                assert any(m & ~block == (1 << i) for block in conflicts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    sides = sorted(original() - LINE)
    print("Candidates for frame collisions", [d for d, _ in center_collisions()])
    for title, conflicts in zip(("Fixed", "Any axes"), collisions(sides), strict=True):
        print(title)
        describe(sides, conflicts)
