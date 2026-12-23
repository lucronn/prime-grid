"""Disjoint three-moment replacements and checks of the four-moment search."""

from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations, count
from math import gcd
from pathlib import Path
from sys import argv

from prime_thirteen_triples_check import CENTER, CSV_SHA256, LINE, powers, prime, witness_lines

ORDERS = tuple(range(1, 14))
UNIT = 30
REFERENCE = tuple((x-CENTER)//UNIT for x in LINE)
TARGET = powers(LINE)
PAIRS = tuple(combinations(ORDERS, 2))


def generate(binary, path):
    from prime_thirteen_triples import construct
    with path.open("w", encoding="ascii") as output:
        for unit in (330, 210):
            for row in construct(binary, unit=unit):
                print(*(y*(unit//UNIT) for y in row), file=output)


def alternatives(extra_path):
    path = Path(__file__).with_name("prime_thirteen_triples.html")
    rows = [tuple(map(int, line.split())) for line in witness_lines(path)]
    digest = sha256()
    for row in sorted(rows):
        digest.update((",".join(map(str, row))+"\n").encode("ascii"))
    assert digest.hexdigest() == CSV_SHA256
    choices = {tuple(y*13 for y in row) for row in rows}
    if extra_path:
        with extra_path.open(encoding="ascii") as source:
            choices.update(tuple(map(int, line.split())) for line in source)
    groups = defaultdict(list)
    for row in sorted(choices):
        preserved = tuple(i for i, y in enumerate(REFERENCE, 1) if y in row)
        assert len(preserved) == 3
        for pair in combinations(preserved, 2):
            groups[pair].append(row)
    assert sorted(groups) == list(PAIRS)
    return groups


def radius(row):
    return max(-row[0], row[-1])


class Choices:
    """One bit per possible row. Selection removes every intersecting row."""

    def __init__(self, pair, rows):
        self.rows = sorted(rows, key=lambda row: (radius(row), row))
        self.radii = [radius(row) for row in self.rows]
        by_point = defaultdict(int)
        for i, row in enumerate(self.rows):
            for y in row:
                by_point[y] |= 1 << i
        hidden = {REFERENCE[j-1] for j in pair}
        self.groups = tuple(by_point[y] for y in REFERENCE if y not in hidden)
        self.by_point = by_point
        self.hidden = hidden
        self.forbidden = []
        for row in self.rows:
            blocked = 0
            for y in row:
                if y not in hidden:
                    blocked |= by_point[y]
            self.forbidden.append(blocked)
        self.calls = 0

    def select(self, available, groups):
        self.calls += 1
        if not groups:
            return ()
        best = min(groups, key=lambda group: (available & group).bit_count())
        options = best & available
        if not options:
            return None
        rest = tuple(g for g in groups if g != best)
        while options:
            bit = options & -options
            i = bit.bit_length()-1
            found = self.select(available & ~self.forbidden[i], rest)
            if found is not None:
                return (self.rows[i],) + found
            options ^= bit
        return None

    def at(self, bound):
        size = sum(r <= bound for r in self.radii)
        return self.select((1 << size)-1, self.groups)

    def cross(self):
        """Cover the other diagonal by the same chosen rows."""
        allowed = (1 << sum(r <= REFERENCE[-1] for r in self.radii))-1
        middle = self.groups[5]
        for i, row in enumerate(self.rows):
            if not (middle & allowed & (1 << i)):
                continue
            one = multiple = 0
            for y in row:
                if y in REFERENCE:
                    continue
                containing = self.by_point[y]
                multiple |= one & containing
                one |= containing
            # Each noncentral row supplies one of ten distinct reverse
            # entries. The middle row already supplies their common center.
            possible = allowed & ~multiple & (one ^ middle)
            selected = self.select(possible, self.groups)
            if selected:
                return selected, set(row)-self.hidden
        return None, None


def board(pair, selection, reverse=None):
    """Put the unused original primes down the main diagonal."""
    keep = {REFERENCE[i-1] for i in pair}
    diagonal = [y for y in REFERENCE if y not in keep]
    answer = []
    for j, anchor in enumerate(diagonal):
        row, = (row for row in selection if anchor in row)
        rest = sorted(set(row)-set(REFERENCE))
        rest.insert(j, anchor)
        if reverse:
            other, = reverse.intersection(rest)
            i = rest.index(other)
            rest[i], rest[10-j] = rest[10-j], rest[i]
        answer.append(tuple(rest))
    verify(pair, answer, reverse is not None)
    return answer


def verify(pair, square, both=False):
    retained = {LINE[i-1] for i in pair}
    diagonal = [p for p in LINE if p not in retained]
    cells = [CENTER+UNIT*y for row in square for y in row]
    assert len(square) == 11 and len(cells) == len(set(cells)) == 121
    assert all(prime(x) for x in [*cells, *retained])
    assert not set(cells).intersection(retained)
    assert cells[::12] == diagonal
    required = powers(diagonal)
    checks = list(square)
    if both:
        assert min(cells) >= LINE[0] and max(cells) <= LINE[-1]
        checks.append([row[10-j] for j, row in enumerate(square)])
    fourths = {required[3]}
    for row in checks:
        assert len(row) == 11
        actual = powers([CENTER+UNIT*y for y in row])
        assert actual[:3] == required[:3] and actual[3] not in fourths
        fourths.add(actual[3])


def construct(extra_path, path, cross=False):
    sets = alternatives(extra_path)
    sizes = Counter()
    answers = {}
    fourths = set()
    visited = 0
    single = 0
    for pair in PAIRS:
        if cross:
            only210 = [row for row in sets[pair] if all(y % 7 == 0 for y in row)]
            selected = None
            for candidates in (only210, sets[pair]):
                if not candidates:
                    continue
                # The lower three moments agree, so comparing the fourth
                # powers of centered offsets also compares the original totals.
                fresh = [row for row in candidates if sum(y**4 for y in row) not in fourths]
                search = Choices(pair, fresh)
                selected, other = search.cross()
                visited += search.calls
                if selected:
                    single += int(candidates is only210)
                    break
            if selected:
                answers[pair] = board(pair, selected, other)
                for row in (*selected, other | search.hidden):
                    value = sum(y**4 for y in row)
                    assert value not in fourths
                    fourths.add(value)
                sizes[462] += 1
            continue
        search = Choices(pair, sets[pair])
        low, high = 461, 540
        selected = None
        while high-low > 1:
            bound = 462 if extra_path and low == 461 else (low+high)//2
            attempt = search.at(bound*13)
            if attempt is None:
                low = bound
            else:
                high = (max(map(radius, attempt))+12)//13
                selected = attempt
        visited += search.calls
        sizes[high] += 1
        if selected is not None:
            answers[pair] = board(pair, selected)
        print("Pair, radius in units of 390, nodes", *pair, high if selected else "none", search.calls)
    print("Visits", visited, "full boards", len(answers), "original interval", sizes[462])
    print("Histogram", sorted(sizes.items()))
    if cross:
        print("Boards on the 210 grid alone, different alternatives", single, len(fourths))
    if len(answers) < len(PAIRS):
        print("No full board", sorted(set(PAIRS)-answers.keys()))
    if not path:
        return
    payload = "\n".join(" ".join(map(str, [*pair, *sum(grid, ())]))
                        for pair, grid in answers.items()) + "\n"
    path.write_text(payload, encoding="ascii")
    print("Boards SHA-256", sha256(payload.encode("ascii")).hexdigest())


def check_weaker(path):
    seen = set()
    matches = []
    kept = Counter()
    for line in path.read_text(encoding="ascii").splitlines():
        residual, *positions = map(int, line.split())
        assert len(positions) == 13 and sorted(set(positions)) == positions
        assert max(map(abs, positions)) <= 1011
        values = tuple(CENTER+210*y for y in positions)
        assert values not in seen and all(map(prime, values))
        seen.add(values)
        common = len(set(values).intersection(LINE))
        assert common >= 2
        kept[common] += 1
        actual = powers(values)
        assert actual[:3] == TARGET[:3] and actual[3] != TARGET[3]
        assert actual[3]-TARGET[3] == 210**4 * 143**2 * residual
        assert residual % 143**2
        matches.append((max(map(abs, positions)), residual, values))
    print("Weaker matches by number retained", sorted(kept.items()))
    base = 25*7*143**2
    for bound in (1011, 858):
        rows = [(q, values) for extent, q, values in matches if extent <= bound]
        first = next(m for m in count(1) if all(q % m for q, _ in rows))
        assert first > 1 and gcd(first, 210) == 1
        for m in range(1, first):
            assert any((powers(x)[3]-TARGET[3]) % (base*m) == 0 for q, x in rows if q % m == 0)
        assert all((powers(x)[3]-TARGET[3]) % (base*first) for _, x in rows)
        print("Radius, alternatives, first multiplier and modulus", bound*210, len(rows), first, base*first)
        print("Final smaller witness", next((q, v) for q, v in rows if q % (first-1) == 0))
        print("Ordinary fourth-power remainder", TARGET[3] % (base*first))
        print("Alternatives per number kept", sorted(Counter(len(set(v) & set(LINE)) for _, v in rows).items()))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    if len(argv) == 4 and argv[1] == "generate":
        generate(Path(argv[2]).resolve(), Path(argv[3]))
    elif len(argv) == 4 and argv[1] in ("construct", "cross"):
        construct(Path(argv[2]).resolve(), Path(argv[3]), argv[1] == "cross")
    elif argv[1:] == ["original"]:
        construct(None, None)
    elif len(argv) == 3 and argv[1] == "weaker":
        check_weaker(Path(argv[2]))
    else:
        raise SystemExit("Use original, generate BINARY ROWS, construct|cross ROWS BOARDS or weaker MATCHES")
