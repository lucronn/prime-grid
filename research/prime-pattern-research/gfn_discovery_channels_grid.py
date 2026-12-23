"""Exact optimal simultaneous messages on tiny hidden residue grids."""

from fractions import Fraction
from itertools import combinations, product


def model(k, columns, forms):
    """Each bit position is an equiprobable complete assignment of the seeds."""
    symbols = list(product(range(k), repeat=columns))
    locations = [[0]*len(symbols) for _ in forms[0]]
    wins = [0]*len(forms)
    for index, state in enumerate(product(range(len(symbols)), repeat=len(locations))):
        bit = 1 << index
        for seed, label in enumerate(state):
            locations[seed][label] |= bit
        vectors = tuple(zip(*(symbols[label] for label in state), strict=True))
        for i, form in enumerate(forms):
            if all(sum(a*x for a, x in zip(form, col, strict=True)) % k != k//2
                   for col in vectors):
                wins[i] |= bit
    size = len(symbols)**len(locations)
    assert all(Fraction(w.bit_count(), size) == Fraction(k-1, k)**columns for w in wins)
    return symbols, locations, wins, size


def choices(wins, quota):
    """Masks for the union of successes in each eligible selection."""
    for selection in combinations(wins, quota):
        event = 0
        for win in selection:
            event |= win
        yield event


def binary_maps(locations):
    # Complementing the bit is a decoder relabeling. Fix zero's message to zero.
    options = [0]
    for mask in locations[1:]:
        options.extend([mask | old for old in options])
    return options


def binary_cells(messages, size):
    cells = [(1 << size)-1]
    for message in messages:
        cells = [piece for c in cells for piece in (c & message, c & ~message) if piece]
    return cells


def score(cells, selections):
    return sum(max((cell & event).bit_count() for event in selections) for cell in cells)


def exhaustive(grid):
    """Optimize the selected set separately on every transcript, for each quota."""
    _, locations, wins, size = grid
    actions = [list(choices(wins, t)) for t in range(1, len(wins))]
    best = [0]*len(actions)
    balanced = [0]*len(actions)
    for messages in product(*(binary_maps(row) for row in locations)):
        cells = binary_cells(messages, size)
        even = all(mask.bit_count() == size//2 for mask in messages)
        for i, selections in enumerate(actions):
            hits = score(cells, selections)
            best[i] = max(best[i], hits)
            if even:
                balanced[i] = max(balanced[i], hits)
    full, = choices(wins, len(wins))
    return [(score([full], selections), balanced[i], best[i], full.bit_count())
            for i, selections in enumerate(actions)]


def witness(grid, send, quota):
    """Replay a concrete coding rule by grouping states with equal message tuples."""
    symbols, locations, wins, size = grid
    groups = {}
    for index, state in enumerate(product(symbols, repeat=len(locations))):
        transcript = tuple(send(i, x) for i, x in enumerate(state))
        groups[transcript] = groups.get(transcript, 0) | (1 << index)
    assert sum(mask.bit_count() for mask in groups.values()) == size
    return score(groups.values(), list(choices(wins, quota)))


def four_cells():
    forms = [(1,0,1,0), (1,0,0,1), (0,1,1,0), (0,1,0,1)]
    grid = model(2, 2, forms)
    result = exhaustive(grid)
    assert result == [(64, 112, 116, 172), (112, 168, 168, 172), (148, 172, 172, 172)]
    for quota, row in enumerate(result, 1):
        def bit(i, vector):
            if quota == 1 and i % 2 == 0:
                return vector == (0, 1)
            return vector[0] != vector[1]

        assert witness(grid, bit, quota) == row[2]
        print("Four cells, quota", quota, "fixed / balanced / best / full", *row, "of 256")


def two_actions(grid):
    """Optimize Y's bit analytically for every binary partition of X."""
    _, (xs, ys), (left, right), size = grid
    assert all((y & left).bit_count() == (y & right).bit_count() for y in ys)
    best = 0
    for message in binary_maps(xs):
        a, b = message & left, message & right
        # Conditional on y, the two X cells have opposite signed preferences.
        gain = sum(abs((a & y).bit_count()-(b & y).bit_count()) for y in ys)
        best = max(best, gain)
    fixed = left.bit_count()
    assert fixed + best <= (left | right).bit_count() <= size
    return fixed, fixed+best, (left | right).bit_count()


def first_odd(_, vector):
    return next((x for x in vector if x % 2), 0) == 1


def nonunit_bit(sender, vector):
    odd = any(x % 2 for x in vector)
    if sender == 0:
        return all(vector) and odd
    return any(vector) and not odd


def two_bits(sender, vector):
    """Fill absent odd coordinates, using opposite conventions for X and Y."""
    x, y = vector
    if x % 2 and y % 2:
        return x, y
    if x % 2:
        return x, 4-x if sender else x
    if y % 2:
        return y if sender else 4-y, y
    return 1, 1


def affine_best(grid):
    symbols, locations, wins, size = grid
    options = []
    for row in locations:
        maps = []
        for selector in range(16):
            masks = [mask for mask, (a, b) in zip(row, symbols, strict=True)
                     if ((4*a+b) & selector).bit_count() % 2]
            maps.append(sum(masks))
        options.append(maps)
    return max(score(binary_cells(maps, size), wins) for maps in product(*options))


def two_columns():
    for coefficient in (-1, 2):
        forms = [(1,1), (1,coefficient)]
        single = model(4, 1, forms)
        fixed, _, best, full = exhaustive(single)[0]
        assert two_actions(single) == (fixed, best, full)
        grid = model(4, 2, forms)
        scores = two_actions(grid)
        affine = affine_best(grid)
        assert affine == 168
        print("Mod 4, slopes 1 and", coefficient, "fixed / best bit / full", *scores, "of 256")
        if coefficient == -1:
            assert scores == (144, 172, 188)
            assert witness(grid, first_odd, 1) == scores[1]
            two = witness(grid, two_bits, 1)
            assert two == scores[2]
            # A sender with access to both seeds can disclose the first win.
            _, _, wins, size = grid
            joint = score(binary_cells([wins[0]], size), wins)
            assert joint == scores[2] > scores[1]
            # Duplicate the first column. Every allowed local message on (r,r)
            # is a function of r alone, giving the single-column optimum.
            assert (fixed, best, full) == (12, 14, 14)
            print("Affine / two bits / joint bit", affine, two, joint, "of 256. Repeated column", best, "of 16")
        else:
            assert (fixed, best, full) == (12, 15, 15)
            assert scores == (144, 184, 207)
            assert witness(grid, nonunit_bit, 1) == scores[1]
            symbols, (xs, _), (_, nonunit), _ = grid
            odd = sum(mask for mask, v in zip(xs, symbols, strict=True) if all(x%2 for x in v))
            assert (odd & nonunit).bit_count() == odd.bit_count() == 64
            assert Fraction(odd.bit_count(), nonunit.bit_count()) == Fraction(4, 9)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable exact protocol checks")
    four_cells()
    two_columns()
