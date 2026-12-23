"""Independent sparse check of the depth-two boundary in aligned coordinates."""

from time import process_time

from flint import ctx

from proth_diffusion_compose import advance_span, apply, monomials
from proth_diffusion_normalize import SELECTED, SYMBOLS, digit, initial
from proth_eta import EXPONENT


N = EXPONENT-4
P, Q, R = 166096397, 83048198, 41524099
WIDTH = R-10


def repeated(code, matrix, count):
    """Skip whole periods only after the exact vector repeats."""
    seen = {}
    while count:
        if code in seen:
            count %= seen[code]-count
            if not count:
                break
        seen[code] = count
        code = apply(code, matrix)
        count -= 1
    return code


def transpose(matrix):
    columns = [0]*len(matrix)
    for i, row in enumerate(matrix):
        for j in monomials(row):
            columns[j] |= 1 << i
    return columns


def suffix(start, branch):
    """Low-first runs of (X,16A-8X) from the first sparse term upward."""
    x_bits = {P, Q, R, R-1}
    a_bits = {2*P, 2*Q, 2*R-1}
    if branch == 3:
        a_bits.add(2*R-2)
    positive = {i+4 for i in a_bits}
    negative = {i+3 for i in x_bits}
    carry = 0
    low = start
    for bit in sorted(x_bits | positive | negative | {N}):
        assert bit >= low and carry in (0, -1)
        if bit > low:
            yield -carry, bit-low
        if bit == N:
            break
        carry, v = divmod(carry+int(bit in positive)-int(bit in negative), 2)
        yield 2*int(bit in x_bits)+v, 1
        low = bit+1
    assert not carry


def sample(forward, goal):
    """Evaluate the small triangle directly, without the span recurrence."""
    for branch in (2, 3):
        hits = []
        for a in range(38):
            for y in range(a+1):
                v = 16*a-8*y
                state = 1
                for bit in range(10):
                    symbol = 2*((y >> bit) & 1)+((v >> bit) & 1)
                    state = apply(state, forward[symbol])
                for symbol, count in suffix(10, branch):
                    state = repeated(state, forward[symbol], count)
                if (state & goal).bit_count() % 2:
                    hits.append((y, a))
        assert hits == ([(0, 0), (1, 1), (2, 2)] if branch == 3 else [])
        print("branch, direct tests, hits", branch, 38*39//2, hits)


def insert(states, key, row):
    basis = states.setdefault(key, {})
    while row:
        pivot = row.bit_length()-1
        if pivot not in basis:
            basis[pivot] = row
            return
        row ^= basis[pivot]


def contained(first, second):
    for key, basis in first.items():
        other = second.get(key, {})
        for row in basis.values():
            while row:
                pivot = row.bit_length()-1
                if pivot not in other:
                    return False
                row ^= other[pivot]
    return True


def dimension(states):
    return sum(len(basis) for basis in states.values())


def close_spans(start, forward, offset):
    """Group rows by a signed coordinate carry and a subtraction borrow."""
    # Offset inputs (y,a) use V=16a-8y. The lower-bound test reads (x,W)
    # with V=8W. The optional final coordinate marks the expected hits.
    if offset:
        matrices = [list(row)+[0] for row in forward]
        flag = 1 << len(forward[0])
        length, initial_length = WIDTH, 2
    else:
        matrices = forward
        length, initial_length = N-8, 0
    history = [start]
    for step in range(initial_length+1, 32):
        following = {}
        for (carry, borrow), basis in history[-1].items():
            for x, a in SYMBOLS:
                incoming = 16*a-8*x if offset else 8*a
                high, v = divmod(carry+incoming, 2)
                key = high, int(a-x-borrow < 0)
                matrix = matrices[2*x+v]
                if offset:
                    matrix[-1] = flag if x == a == 0 else 0
                for row in basis.values():
                    insert(following, key, apply(row, matrix))
        if len(history) >= 2 and dimension(following) == dimension(history[-2]):
            if contained(following, history[-2]):
                print("equal span lengths, dimension", step-2, step, dimension(following))
                return history[-1] if (length-step) % 2 else following
        history.append(following)
    raise AssertionError("two-step cycle not reached")


def finish(states, reverse, column, bits, marker=0):
    """Flush the carry for every zero-borrow basis and test the output."""
    tests = 0
    for (carry, borrow), basis in states.items():
        if borrow:
            continue
        assert 0 <= carry < 1 << bits
        end = column
        for bit in reversed(range(bits)):
            end = apply(end, reverse[(carry >> bit) & 1])
        for row in basis.values():
            assert not (row & (end | marker)).bit_count() % 2
            tests += 1
    return tests


def interval(forward, reverse, goal):
    """Prove the response on every 0 <= y <= a < 2^WIDTH."""
    flag = 1 << len(forward[0])
    start = {}
    for y in range(4):
        for a in range(4):
            carry, v = divmod(16*a-8*y, 4)
            state = 1
            for bit in range(2):
                symbol = 2*((y >> bit) & 1)+((v >> bit) & 1)
                state = apply(state, forward[symbol])
            if y == a and y < 3:
                state |= flag
            insert(start, (carry, int(y > a)), state)
    states = close_spans(start, forward, True)
    for branch in (2, 3):
        column = goal
        for symbol, count in reversed(list(suffix(WIDTH+4, branch))):
            column = repeated(column, reverse[symbol], count)
        if branch == 2:
            assert not column
        tests = finish(states, reverse, column, 4, flag if branch == 3 else 0)
        print("branch, offset basis tests", branch, tests)


def lower_bound(forward, reverse, goal):
    """The response vanishes on all 0 <= x <= W <= M/256."""
    start = {(0, 0): {0: 1}}
    states = close_spans(start, forward, False)
    tests = finish(states, reverse, repeated(goal, reverse[0], 5), 3)
    # W = M/256 sets bit N-5 of V. At bit N-8 of x either choice
    # is allowed if x has no lower bits, and only zero otherwise.
    column = repeated(goal, reverse[0], 4)
    column = apply(column, reverse[1])
    column = repeated(column, reverse[0], 2)
    below = apply(column, reverse[0])
    rows, _ = advance_span([1], [forward[0], forward[2]], N-8)
    assert all(not (row & below).bit_count() % 2 for row in rows)
    equal = apply(column, reverse[2])
    first = repeated(1, forward[0], N-8)
    assert not (first & equal).bit_count() % 2
    print("strict, equality x below, equality x equal tests", tests, len(rows), 1)


def replay():
    assert 2*P+1 == N-8 and 2*Q+1 == P and 2*R == Q
    assert len(SELECTED) == 33
    machine = initial(False)
    for depth in range(2):
        machine = digit(machine, depth, False)
    edges, finals = machine
    assert len(edges) == 91
    forward = list(zip(*edges))
    reverse = list(map(transpose, forward))
    goal = sum(1 << i for i, output in enumerate(finals) if output & 1)
    sample(forward, goal)
    interval(forward, reverse, goal)
    lower_bound(forward, reverse, goal)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    replay()
    print("CPU seconds", round(process_time()-start, 4))
