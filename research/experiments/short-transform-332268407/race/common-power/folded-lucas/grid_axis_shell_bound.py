"""Sharp probability that the first occupied binary shell has one or two points."""
from collections import Counter
from fractions import Fraction
from functools import cache
from math import prod
from time import process_time


def factor(d):
    return Fraction((1 << (d+1))-2, (1 << (d+1))-1)


def path_success(m, dimensions):
    size = 1 << (m+1)
    return (Fraction(1 << len(dimensions), size)
            + Fraction(size-1, size) * prod(map(factor, dimensions)))


def flat(m, d):
    return 1 - (1 - Fraction(1 << d, 1 << m)) * Fraction(
        (1 << (d-1))-1, (1 << (d+1))-1)


def bound():
    # Check both coefficients of the conditional recurrence for every state.
    states = 0
    for m in range(2, 24):
        for d in range(2, m+1):
            q = Fraction((1 << (m-d))-1, (1 << m)-1)
            beta = Fraction(1, 1 << (m+1))
            previous = Fraction(1, 1 << m)
            assert (1-beta)*factor(d) == (1-previous)*(q*factor(d)/2 + 1-q)
            assert 2*beta == q*previous + (1-q)*previous
            states += 1

    m = 23
    values = [flat(m, d) for d in range(1, m+1)]
    assert values == [path_success(m, range(d, 1, -1)) for d in range(1, m+1)]
    best = min(values)
    assert [i+1 for i, x in enumerate(values) if x == best] == [12]
    assert best == Fraction(12_584_959, 16_775_168)
    print("Recurrence states, flat minimum, decimal", states, best, float(best))
    print("Worst success for dimensions 11, 12, 13", [float(x) for x in values[10:13]])

    # Independent lower bound allowing a new adversarial dimension at each state.
    previous_failures = [0, 0]
    for m in range(2, 24):
        current = [0, 0]
        for d in range(2, m+1):
            q = Fraction((1 << (m-d))-1, (1 << m)-1)
            repeat = previous_failures[d] if d < m else 0
            current.append(q*(1 + repeat)/2 + (1-q)*max(previous_failures[:d]))
        previous_failures = current
    weaker = 1-max(previous_failures)
    assert 0 < best-weaker < Fraction(1, 10**12)
    print("Coarse lower bound and gap", float(weaker), float(best-weaker))


def linear_maps(m):
    """Append one independent column at a time, yielding complete image tables."""
    size = 1 << m

    def extend(images):
        if len(images) == size:
            yield images
            return
        for column in range(1, size):
            if column not in images:
                yield from extend(images + [v ^ column for v in images])

    yield from extend([0])


def predictions(m, selections):
    """Enumerate nonconstant affine cuts and pre-sample their strict dimension paths."""
    size = 1 << m
    masks = [sum(1 << x for x in range(size) if (x & a).bit_count() % 2)
             for a in range(size)]

    @cache
    def paths(selected):
        if selected.bit_count() <= 2:
            return {(): Fraction(1)}
        children = []
        for mask in masks:
            left = mask & selected
            if left and left != selected:
                children.extend((left, selected ^ left))
        # Each linear functional constant on this set annihilates its difference space.
        constant = size - len(children)//2
        d = m - (constant.bit_length()-1)
        assert constant == 1 << (m-d)
        distribution = Counter()
        for child in children:
            for suffix, probability in paths(child).items():
                distribution[(d,) + suffix] += probability / len(children)
        assert sum(distribution.values()) == 1
        return distribution

    return [sum(probability*path_success(m, path)
                for path, probability in paths(selected).items()) for selected in selections]


def enumerate_shells(m, selections):
    """Count the event directly on the image of each set under every affine map."""
    size = 1 << m
    counts = [0]*len(selections)
    maps = 0
    for images in linear_maps(m):
        for shift in range(size):
            shells = [0]*(m+1)
            for x, y in enumerate(images):
                shells[(y ^ shift).bit_length()] |= 1 << x
            for index, selected in enumerate(selections):
                for shell in shells:
                    hits = selected & shell
                    if hits:
                        counts[index] += hits.bit_count() <= 2
                        break
            maps += 1
    assert maps == size*prod(size-(1 << i) for i in range(m))
    actual = [Fraction(count, maps) for count in counts]
    assert actual == predictions(m, selections)
    assert min(actual) == min(flat(m, d) for d in range(1, m+1))
    print("Dimension, maps, selections, cases, minimum",
          m, maps, len(selections), maps*len(selections), min(actual))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    start = process_time()
    bound()
    for dimension in range(1, 4):
        enumerate_shells(dimension, range(1, 1 << (1 << dimension)))
    enumerate_shells(4, [1, 3, 7, 15, 0x17, 0x113, 0x137, 0xFF,
                         0x1248, 0x5555, 0xFFE9, 0xFFFF])
    print("CPU seconds", process_time()-start)
