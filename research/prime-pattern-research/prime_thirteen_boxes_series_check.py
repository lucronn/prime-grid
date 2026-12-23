"""Independent integer check of translated six-row covers through length 18,000.

Each state describes which of the next seven sites are already covered.
The counting variable is the number of shift decisions k = n - 7.
"""
from collections import deque
from fractions import Fraction
from itertools import combinations


HOLES = tuple(combinations(range(1, 7), 2))
TRIPLETS = (3, 4)
CHALLENGER = (1, 6)


def transitions(holes):
    pattern = 255 - sum(1 << h for h in holes)
    # Each step must cover the current site. A shift adds eight sites
    # minus the holes, after which we forget the now-settled first bit.
    reachable = {0}
    todo = [0]
    graph = {}
    while todo:
        bits = todo.pop()
        choices = [(bits | pattern) >> 1]
        if bits & 1:
            choices.append(bits >> 1)
        graph[bits] = choices
        for target in choices:
            if target not in reachable:
                reachable.add(target)
                todo.append(target)
    states = sorted(reachable)
    index = {bits: i for i, bits in enumerate(states)}
    assert states[0] == 0 and states[-1] == 127
    return [[index[target] for target in graph[bits]] for bits in states]


def recurrence(holes):
    # v[k][i] counts completions from state i after k more decisions.
    # With no decisions left, all seven remaining sites must be covered.
    graph = transitions(holes)
    dim = len(graph)
    vector = [0] * (dim - 1) + [1]
    history = []
    basis = []
    for degree in range(dim + 1):
        # Reduce [v[k] | e[k]] by earlier rows, retaining the polynomial
        # relation so that we can check it on the full integer vectors.
        row = list(map(Fraction, vector)) + [Fraction(i == degree) for i in range(dim + 1)]
        for pivot, basis_row in basis:
            scale = row[pivot]
            if scale:
                row = [x - scale*y for x, y in zip(row, basis_row)]
        pivot = next((i for i in range(dim) if row[i]), None)
        if pivot is None:
            assert row[dim + degree] == 1
            coefficients = tuple(-int(x) for x in row[dim:dim + degree])
            # The same relation holds at every later step by linearity.
            assert all(value == sum(c*v[i] for c, v in zip(coefficients, history))
                       for i, value in enumerate(vector))
            return [v[0] for v in history], coefficients
        basis.append((pivot, [x / row[pivot] for x in row]))
        history.append(vector)
        vector = [sum(vector[j] for j in choices) for choices in graph]
    raise AssertionError("Expected a linear dependence")


def counts(initial, coefficients):
    window = deque(initial, maxlen=len(initial))
    terms = [(i, c) for i, c in enumerate(coefficients) if c]
    yield from initial
    while True:
        value = sum(c * window[i] for i, c in terms)
        window.append(value)
        yield value


def direct(holes, n):
    rows = set(range(8)).difference(holes)
    available = [{r+t for r in rows} for t in range(n-7)]
    subsets = [set()]
    for cover in available:
        subsets += [previous | cover for previous in subsets]
    return sum(len(union) == n for union in subsets)


def check(limit=18_000):
    streams = {}
    for holes in HOLES:
        initial, coefficients = recurrence(holes)
        streams[holes] = counts(initial, coefficients)
        if holes in (TRIPLETS, CHALLENGER):
            print("Holes, initial values, coefficients oldest first", holes, initial, coefficients)
    changes = []
    previous = None
    for n in range(7, limit + 1):
        totals = {holes: next(stream) for holes, stream in streams.items()}
        if 8 <= n <= 17:
            assert all(count == direct(holes, n) for holes, count in totals.items())
        if n >= 12:
            maximum = max(totals.values())
            winners = tuple(h for h in HOLES if totals[h] == maximum)
            if not changes or changes[-1][1] != winners:
                changes.append((n, winners, previous, totals))
        previous = totals
    return changes


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    for n, winners, before, after in check():
        print("Leader from", n, winners)
        for length, totals in ((n - 1, before), (n, after)):
            delta = totals[TRIPLETS] - totals[CHALLENGER]
            print(length, "signed gap in bits", abs(delta).bit_length(),
                  "gap modulo 10^12", delta % 10**12, "relative gap", delta / max(totals.values()))
