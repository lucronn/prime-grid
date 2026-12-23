"""Independent aligned-coordinate certificate for the first 59-band contribution."""

from time import process_time
from unittest.mock import patch

from flint import ctx

import proth_diffusion_normalize as aligned
from proth_diffusion_boundarycheck import (N, contained, dimension, insert, repeated,
                                           transpose)
from proth_diffusion_compose import apply
from proth_diffusion_minproject import QUADRATIC


L = N//2
WIDTH = L-5


def machine():
    """Build the aligned machine with the 59-band terminal selection."""
    assert len(QUADRATIC) == 59
    with patch.object(aligned, "SELECTED", QUADRATIC):
        current = aligned.initial(False)
    for depth in range(2):
        current = aligned.digit(current, depth, False)
    edges, finals = current
    assert len(edges) == 93
    forward = list(zip(*edges))
    reverse = list(map(transpose, forward))
    goal = sum(1 << i for i, out in enumerate(finals) if out & 1)
    return forward, reverse, goal


def low_space(forward):
    """Use a marker for the two expected responses and group by carry and borrow."""
    flag = 1 << len(forward[0])
    first = {}
    for x in range(4):
        for a in range(4):
            carry, v = divmod(16*a-8*x, 4)
            row = 1
            for bit in range(2):
                row = apply(row, forward[2*((x >> bit) & 1)+((v >> bit) & 1)])
            if x == a and x in (1, 2):
                row |= flag
            insert(first, (carry, int(x > a)), row)
    history = [first]
    assert WIDTH % 2 == (N-7) % 2 == 0
    for length in range(3, 30):
        following = {}
        for (carry, borrow), basis in history[-1].items():
            for x, a in aligned.SYMBOLS:
                high, v = divmod(carry+16*a-8*x, 2)
                key = high, int(x+borrow > a)
                matrix = forward[2*x+v]+(flag if x == a == 0 else 0,)
                for row in basis.values():
                    insert(following, key, apply(row, matrix))
        if len(history) >= 2 and dimension(history[-2]) == dimension(following):
            if contained(following, history[-2]):
                print("Equal spans at lengths", length-2, length)
                print("Consecutive dimensions", dimension(history[-1]), dimension(following))
                return history[-1] if length % 2 else following
        history.append(following)
    raise AssertionError("No two-step repetition found")


def prepend(column, reverse, bits, high_x, high_v):
    assert 0 <= high_x < 1 << bits and 0 <= high_v < 1 << bits
    for bit in reversed(range(bits)):
        symbol = 2*((high_x >> bit) & 1)+((high_v >> bit) & 1)
        column = apply(column, reverse[symbol])
    return column


def threshold(space, reverse, goal):
    """Check every x <= A < 3*2^(N-7), ignoring the marker coordinate."""
    counts = []
    for high_a in range(3):
        count = 0
        for (carry, borrow), basis in space.items():
            for high_x in range(high_a+1-borrow):
                high_v = carry+16*high_a-8*high_x
                end = prepend(goal, reverse, 7, high_x, high_v)
                for row in basis.values():
                    assert (row & end).bit_count() % 2 == 0
                    count += 1
        counts.append(count)
    print("Threshold checks by high A", counts)


def triangle(space, forward, reverse, goal):
    """After WIDTH low columns the high parts are 8 and 2^(L+5)-64+carry."""
    flag = 1 << len(forward[0])
    top = repeated(apply(goal, reverse[0]), reverse[1], L-1)
    count = 0
    for (carry, borrow), basis in space.items():
        if borrow:
            continue
        assert 0 <= carry < 16
        end = prepend(top, reverse, 6, 8, carry) | flag
        for row in basis.values():
            assert (row & end).bit_count() % 2 == 0
            count += 1
    print("Triangle basis checks", count)

    # Evaluate small offsets directly and include one offset outside the triangle.
    hits = []
    for b in range(32):
        for y in range(b+1):
            v = 16*b-8*y
            row = 1
            for bit in range(9):
                symbol = 2*((y >> bit) & 1)+((v >> bit) & 1)
                row = apply(row, forward[symbol])
            row = repeated(row, forward[0], WIDTH-9)
            if (row & prepend(top, reverse, 6, 8, 0)).bit_count() % 2:
                hits.append((y, b))
            if y == b == 1:
                # Adding 2^WIDTH to b increases the high part of V by 16.
                assert (row & prepend(top, reverse, 6, 8, 16)).bit_count() % 2 == 1
    assert hits == [(1, 1), (2, 2)]
    print("Direct tests and hits", 32*33//2, hits)


def replay():
    assert L == 166096401 and 2*83048198 == WIDTH
    forward, reverse, goal = machine()
    space = low_space(forward)
    threshold(space, reverse, goal)
    triangle(space, forward, reverse, goal)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    replay()
    print("CPU seconds", round(process_time()-start, 4))
