"""Exact tail restrictions after summing two unrestricted digits at multiplier 29."""

from time import process_time

from flint import ctx

from proth_diffusion_compose import apply, coordinates, digit, initial, minimize, monomials
from proth_diffusion_bandinverse import resolved
from proth_diffusion_compose import masks
from proth_diffusion_highdigits import REPLACEMENTS
from proth_diffusion_normalize import SELECTED
from proth_eta import EXPONENT

N = EXPONENT-4
P = (N-9)//2
Q = (P-1)//2
R = Q//2
WIDTH = R-10


def transpose(rows):
    columns = [0]*len(rows)
    for i, value in enumerate(rows):
        for j in monomials(value):
            columns[j] |= 1 << i
    return columns


def build(pairs=SELECTED):
    machine = minimize(*initial(pairs, 9))
    for bound in (9, 2):
        machine, _ = digit(machine, bound)
    edges, finals = machine
    columns = tuple(zip(*edges))
    assert set(finals) == {0, 1}
    goal = sum(f << i for i, f in enumerate(finals))
    return columns, tuple(map(transpose, columns)), goal


def same_space(first, second):
    if len(first) != len(second):
        return False
    basis, pivots = [], {}
    for v in first + second:
        coordinates(v, basis, pivots)
    return len(basis) == len(first)


def fixed_length(cols, length, update, transient, start=(0, 0)):
    """For each auxiliary state keep a basis of reachable vectors at exact length."""
    layer = {start: [1]}
    history = []
    for pos in range(40):
        output = {}
        for state, vectors in layer.items():
            for symbol, col in enumerate(cols):
                dest = update(state, pos, *divmod(symbol, 2))
                if dest is None:
                    continue
                basis, pivots = output.setdefault(dest, ([], {}))
                for v in vectors:
                    coordinates(apply(v, col), basis, pivots)
        layer = {state: space for state, (space, _) in output.items() if space}
        k = pos+1
        if k == length:
            return layer
        if k >= transient+2 and k >= 3:
            old = history[-2]
            if layer.keys() == old.keys() and all(
                    same_space(space, old[state]) for state, space in layer.items()):
                print("Equal spaces at lengths", k-2, k, "for length", length)
                return layer if (length-k) % 2 == 0 else history[-1]
        history.append(layer)
    raise AssertionError("No verified two-step span recurrence")


def zeros(v, col, count):
    """Apply a run of zero columns, jumping only identical vectors."""
    seen = {}
    while count:
        if v in seen:
            count %= seen[v]-count
            if not count:
                break
        seen[v] = count
        v = apply(v, col)
        count -= 1
    return v


def small_hits(cols, tail, length):
    hits = []
    for a in range(4):
        for x in range(a+1):
            w = 1
            for i in (0, 1):
                w = apply(w, cols[2*(x >> i & 1)+(a >> i & 1)])
            w = zeros(w, cols[0], length-2)
            if (w & tail).bit_count() % 2:
                hits.append((x, a))
    return hits


def cost_bound(cols, reverse, goal, short):
    """Test the cost threshold, keeping A below four separate for both masks."""
    high = zeros(goal, reverse[0], 8)
    for equality in (False, True):
        def step(state, pos, x, a):
            carry, larger, big = state
            value = carry+2*a-x
            if equality and value % 2:
                return None
            return value//2, larger if x == a else x > a, big or (pos >= 2 and a)

        layer = fixed_length(cols, N-8, step, 2, (0, 0, False))
        vectors = layer[int(equality), False, True]
        assert all((v & high).bit_count() % 2 == 0 for v in vectors)
        print("Equality, dimension of annihilated space", equality, len(vectors))
    hits = small_hits(cols, high, N-8)
    assert hits == ([(1, 1), (2, 2)] if short else [])
    print("Small hits", hits)


def shifted(v, rev, bits):
    """An MSB-first list of nonzero (position, symbol) pairs below bit Q+1."""
    pos = Q+1
    for bit, symbol in bits:
        assert bit < pos
        v = apply(zeros(v, rev[0], pos-bit-1), rev[symbol])
        pos = bit
    return v


def boundary(cols, rev, goal):
    assert N == 2*P+9 and P == 2*Q+1 and Q == 2*R
    # Read all positions strictly above Q.
    v = zeros(goal, rev[0], 8)
    v = apply(v, rev[1])  # A at 2P
    v = apply(zeros(v, rev[0], P-1), rev[2])  # x at P
    v = apply(v, rev[1])  # A at 2Q=P-1
    v = zeros(v, rev[0], Q-1)
    # Digit R=1 gives 101 or 1000 followed by either bit in A.
    digit_one = apply(v, rev[3])
    assert not apply(apply(digit_one, rev[0]), rev[1])
    assert all(not apply(zeros(digit_one, rev[0], 3), rev[b]) for b in (0, 1))

    # For the second alternative A has prefix 010 at Q, Q-1, Q-2.
    alternate = [(Q, 2), (Q-1, 1), (R, 2), (R-1, 2)]
    assert shifted(v, rev, alternate) == 0
    main = [(Q, 2), (Q-1, 1), (Q-2, 1), (R, 2), (R-1, 2)]
    tail = zeros(shifted(v, rev, main), rev[0], R-1-WIDTH)

    def step(state, pos, x, a):
        large, larger = state
        return large or (pos >= 2 and a), larger if x == a else x > a

    vectors = fixed_length(cols, WIDTH, step, 2)[True, False]
    assert all((w & tail).bit_count() % 2 == 0 for w in vectors)
    hits = small_hits(cols, tail, WIDTH)
    assert hits == [(0, 0), (1, 1), (2, 2)]
    print("Residual dimension, small hits", len(vectors), hits)
    print("P, Q, R, exponent of cancelled interval length", P, Q, R, (WIDTH+1)//2)


def shorter_mask():
    selected = set()
    for pair in masks()[49]:
        if resolved(*pair) is None and pair != (49, 17):
            selected.symmetric_difference_update((REPLACEMENTS.get(pair, pair),))
    assert len(selected) == 29 and max(d for d, e in selected) == 29
    return selected


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    for pairs in (SELECTED, shorter_mask()):
        print("Terms", len(pairs))
        cols, rev, goal = build(pairs)
        cost_bound(cols, rev, goal, len(pairs) == 29)
        boundary(cols, rev, goal)
    print("CPU seconds", round(process_time()-start, 4))

