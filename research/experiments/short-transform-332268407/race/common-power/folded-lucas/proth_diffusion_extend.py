"""All high-word response classes in the aligned two-digit computation."""

from time import process_time

from flint import ctx

from proth_diffusion_bands import rank
from proth_diffusion_boundarycheck import repeated, transpose
from proth_diffusion_compose import advance_span, apply, coordinates
from proth_diffusion_normalize import SELECTED, digit, initial
from proth_eta import EXPONENT


N = EXPONENT-4
L = N//2


def low_rows(forward):
    """First impose V = 8x mod 32, then span the exact remaining length."""
    seeds = set()
    for x in range(32):
        state = 1
        for bit in range(5):
            symbol = 2*((x >> bit) & 1)+(((8*x) >> bit) & 1)
            state = apply(state, forward[symbol])
        seeds.add(state)
    rows, _ = advance_span(seeds, forward, L-5)
    assert len(rows) == 40
    return rows


def witness_rows(forward):
    """Legal paths using two digits divisible by 2^(L-9) and a final run."""
    start = 1
    for bit in range(8):
        symbol = 2*((-4 >> bit) & 1)+((-224 >> bit) & 1)
        start = apply(start, forward[symbol])
    start = repeated(start, forward[3], L-9-8)
    rows = set()
    for j in range(10):
        top = 1 << j
        for second in range(512):
            child = 2*top+second
            if second & ~(2*child-1):
                continue
            for first in range(512):
                x = 2*child+first
                if first & ~(2*x-1):
                    continue
                cost = 16*top+4*second+first
                v = 8*(2*cost-x)-1
                x -= 1
                state = start
                for bit in range(9):
                    symbol = 2*((x >> bit) & 1)+((v >> bit) & 1)
                    state = apply(state, forward[symbol])
                rows.add(state)
    for x in (0, 1):
        state = 1
        for bit in range(4):
            symbol = 2*((x >> bit) & 1)+(((8*x) >> bit) & 1)
            state = apply(state, forward[symbol])
        rows.add(repeated(state, forward[0], L-4))
    return rows


def encoder(columns):
    basis, pivots = [], {}
    for column in columns:
        coordinates(column, basis, pivots)
    assert len(basis) == 32

    def encode(value):
        result = coordinates(value, basis, pivots)
        assert len(basis) == 32
        return result

    return encode


def byte_tables(images):
    """Precompute the four byte contributions of a binary linear map."""
    assert len(images) == 32
    result = []
    for offset in range(0, 32, 8):
        values = [0]
        for image in images[offset:offset+8]:
            values.extend([value ^ image for value in values])
        result.append(values)
    return result


def step(states, matrices):
    result = set()
    for a, b, c, d in matrices:
        result.update(a[z & 255] ^ b[(z >> 8) & 255] ^
                      c[(z >> 16) & 255] ^ d[z >> 24] for z in states)
    return result


def high_seeds(reverse, goals, encode, xs, costs):
    """Use the first three high columns, including the high word of V."""
    seeds = set()
    for x in xs:
        for cost in costs:
            column = goals[cost >> 3]
            for bit in (2, 1, 0):
                symbol = 2*((x >> bit) & 1)+((cost >> bit) & 1)
                column = apply(column, reverse[symbol])
            seeds.add(encode(column))
    return seeds


def zero_prefix(seeds, transitions):
    """Saturate runs with x=0 and arbitrary V bits."""
    history = [None, None]
    states = seeds
    for length in range(3, 64):
        parity = length % 2
        if history[parity] == states:
            print("zero prefix repeated at", length-2, length)
            return history
        history[parity] = states
        states = step(states, transitions[parity][:2])
    raise AssertionError("no exact prefix cycle")


def null_vector(columns, rows):
    """The low-word pairing identifies exactly the two vectors in each coset."""
    basis, pivots = [], {}
    relation, keep = [], []
    for i, column in enumerate(columns):
        value = sum(((column & row).bit_count() % 2) << j
                    for j, row in enumerate(rows))
        size = len(basis)
        code = coordinates(value, basis, pivots)
        if len(basis) == size:
            relation.append((1 << i) ^ apply(code, [1 << k for k in keep]))
        else:
            keep.append(i)
    assert len(basis) == 31 and len(relation) == 1 and relation[0]
    return relation[0]


def class_count(states, kernel):
    """Omit both representatives of the zero response if present."""
    pivot = 1 << (kernel.bit_length()-1)
    paired = sum(1 for v in states if v & pivot and (v ^ kernel) in states)
    return len(states)-paired-int(0 in states or kernel in states)


def grow(core, transitions, kernel):
    """Enumerate 2 <= floor(x/2^L) < 2^k for each k. Store both parities."""
    # The one-bit prefix 1 is followed by at least one arbitrary column.
    one = [step(core[1-p], transitions[1-p][2:]) for p in (0, 1)]
    delta = [step(one[1-p], transitions[1-p]) for p in (0, 1)]
    seen = [set(), set()]
    print("h=0 classes, h=1 classes, h=1 preprojection rank", class_count(core[0], kernel),
          class_count(one[0], kernel), rank(one[0]))
    assert rank(one[0]) == rank(delta[0]) == 32
    for k in range(2, 20):
        for parity in (0, 1):
            seen[parity].update(delta[parity])
        if not any(delta):
            print("closed at", k-1, k)
            assert core[0] <= seen[0] and one[0] <= seen[0]
            return seen
        print("k, vectors, classes for h>=2, classes for h>=1",
              k, len(seen[0]), class_count(seen[0], kernel),
              class_count(seen[0] | one[0], kernel))
        delta = [step(delta[1-p], transitions[1-p])-seen[p] for p in (0, 1)]
    raise AssertionError("class closure not reached")


def replay():
    assert N % 4 == 3 and len(SELECTED) == 33
    machine = initial(False)
    for depth in range(2):
        machine = digit(machine, depth, False)
    edges, finals = machine
    forward = list(zip(*edges))
    reverse = list(map(transpose, forward))
    rows = low_rows(forward)
    witnesses = witness_rows(forward)
    assert rank(witnesses) == rank(witnesses.union(rows)) == len(rows)
    print("distinct legal rows and rank", len(witnesses), len(rows))

    goals = [sum(1 << i for i, out in enumerate(finals) if (out >> high) & 1)
             for high in range(10)]
    columns = [advance_span(goals, reverse, length)[0] for length in (4, 3)]
    encode = list(map(encoder, columns))
    transitions = []
    for parity, basis in enumerate(columns):
        transitions.append([byte_tables([encode[1-parity](apply(v, matrix))
                                         for v in basis]) for matrix in reverse])
    kernel = null_vector(columns[0], rows)
    print("kernel", kernel)

    def seeds(xs, costs):
        return high_seeds(reverse, goals, encode[1], xs, costs)

    core = zero_prefix(seeds([0], range(8, 63)), transitions)
    assert core == zero_prefix(seeds([0], range(80)), transitions)
    print("zero prefix sizes", *map(len, core))
    closed = grow(core, transitions, kernel)
    print("closed sizes", *map(len, closed))

    # Every possible high word enters this closed set within seven columns.
    outside = seeds(range(8), range(80))
    for length in range(3, 8):
        parity = length % 2
        outside -= closed[parity]
        print("length and outside", length, len(outside))
        outside = step(outside, transitions[parity])
    assert not outside
    assert class_count(closed[0], kernel) == 131745


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    replay()
    print("CPU seconds", round(process_time()-start, 4))
