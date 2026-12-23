"""Exact large-gap Proth response identities for multiplier 29."""

from collections import Counter
from time import process_time

from flint import ctx

from proth_diffusion_bands import blocks, monomials, radix_rows, weights


MASK = {pair for pair, value in weights(29).items()
        if 12 <= pair[0]-pair[1] <= 16 and (value >> 29) & 1}
OMITTED = {(20, 7), (21, 7), (21, 8), (21, 9), (24, 11),
           (25, 11), (25, 12), (25, 13), (26, 13)}


def tiny_tail(x):
    """Enumerate actual paths, without reducing their multiplicities."""
    if not x:
        yield (), 0
        return
    for digit in range(x % 2, x+1, 2):
        if not digit & ~(2*x+1):
            for suffix, a in tiny_tail((x-digit)//2):
                yield (digit, *suffix), digit+4*a


def strip(base):
    hits = []
    for s in range(1, 16):
        x = 7*base-s
        for h in range(2*s-1, (7*s+11)//4+1):
            if (h+1-s) % 2:
                continue
            child = base-(h+1-s)//2
            first = x-2*child
            if first & ~(2*x+1):
                continue
            for t in range(4):
                second = child-2*t
                if second & ~(2*child+1):
                    continue
                for tail, cost in tiny_tail(t):
                    a = first+4*second+16*cost
                    if 4*a-x+(x & -x) <= 29*base and blocks(x, a, base):
                        hits.append((s, h, first, second, tail, a, blocks(x, a, base)))
    assert hits == [(3, 8, 5*base+3, base-5, (1,), 9*base-1, (29, 16))]


def split_rows(base):
    """Keep the first digit explicit. Reduce equal child paths modulo two."""
    row = radix_rows(2*base)
    for x in range(6*base, 8*base):
        available = 2*x+1-8*base
        first = available
        while True:
            if (x-first) % 2 == 0:
                child = (x-first)//2
                if 4*(first+4*child)-x <= 29*base:
                    for cost in monomials(row(child)):
                        a = first+4*cost
                        if 4*a-x > 29*base:
                            break
                        pair = blocks(x, a, base)
                        if pair in MASK:
                            yield (x, a, child), pair
            if not first:
                break
            first = (first-1) & available


def ordinary_rows(base):
    row = radix_rows(29*base//3)
    for x in range(6*base, 8*base):
        for a in monomials(row(x)):
            pair = blocks(x, a, base)
            if pair in MASK:
                yield x, a


def advance(state, child_bit, cost_bit):
    """Read one column of child and cost, allowing every legal first digit bit."""
    carries, parity = state
    following = set()
    for x, y, z, previous, seen in carries:
        for digit in range(previous+1):
            total = x+2*child_bit+digit
            low = total & 1
            sigma = low and not seen
            if sigma and parity:
                continue
            left = y+2*child_bit-16*cost_bit-3*digit-sigma
            right = z+6*child_bit-16*cost_bit-digit-sigma
            if left & right & 1:
                continue
            key = total//2, left//2, right//2, low, seen or low
            following.symmetric_difference_update((key,))
    return frozenset(following), 1-parity


def terminal(state, high_cost):
    carries, parity = state
    result = set()
    if parity:
        for x, y, z, previous, seen in carries:
            if not seen:
                continue
            for high in (6, 7):
                top = high-x
                if top < 0 or top & ~(2*high+previous):
                    continue
                pair = 3*top-y+16*high_cost, top-z+16*high_cost
                if pair in MASK:
                    result.symmetric_difference_update((pair,))
    return frozenset(result)


def machine():
    """Close the reachable states starting from the mandatory low mask bit."""
    start = (frozenset({(0, 0, 0, 1, False)}), 0)
    states = [start]
    indices = {start: 0}
    moves = []
    outputs = []
    for state in states:
        row = []
        for column in range(4):
            after = advance(state, column >> 1, column & 1)
            if after not in indices:
                indices[after] = len(states)
                states.append(after)
            row.append(indices[after])
        moves.append(row)
        outputs.append([terminal(state, upper) for upper in (0, 1)])
    sizes = Counter(len(carries) for carries, parity in states)
    assert sizes == {0: 2, 1: 377, 2: 1498, 3: 1084, 4: 536}
    return moves, outputs


def response_rank(moves, outputs):
    """Binary column space for the revised mask, closed under four preimages."""
    basis = {}
    pending = []
    for high in (0, 1):
        column = sum(1 << i for i, row in enumerate(outputs)
                     if sum(e > 13 for d, e in row[high]) % 2)
        pending.append(column)
    for vector in pending:
        while vector:
            pivot = vector.bit_length()-1
            if pivot in basis:
                vector ^= basis[pivot]
                continue
            basis[pivot] = vector
            for symbol in range(4):
                pending.append(sum(1 << i for i, row in enumerate(moves)
                                   if (vector >> row[symbol]) & 1))
            break
    return len(basis)


def check_automaton(base, split, moves, outputs):
    expected = set()
    for (x, a, child), pair in split.items():
        cost = (a-x+2*child)//4
        expected.symmetric_difference_update(((child, cost, pair),))
    actual = set()
    row = radix_rows(19*base//16)
    requests = 0
    for child in range(base):
        for cost in monomials(row(child)):
            if 16*cost > 11*base+8*child:
                break
            state = 0
            for bit in range(base.bit_length()-1):
                column = 2*((child >> bit) & 1)+((cost >> bit) & 1)
                state = moves[state][column]
            requests += 1
            actual.update((child, cost, pair) for pair in outputs[state][cost//base])
    assert actual == expected
    revised = Counter((c, a) for c, a, pair in actual if pair[1] > 13)
    return requests, sum(count % 2 for count in revised.values())


def compare(base, moves, outputs):
    strip(base)
    split = dict(split_rows(base))
    assert set(split.values()) <= MASK-OMITTED
    ordinary = Counter((x, a) for x, a, child in split)
    odd = {key for key, count in ordinary.items() if count % 2}
    assert odd == set(ordinary_rows(base))
    full_shift = {}
    half_shift = set()
    for (x, a, child), pair in split.items():
        if pair in {(28, 15), (29, 16)}:
            d, e = pair
            full_shift[x+base, a, child-base//2] = (d-1, e-3)
        if pair == (29, 15) and child >= 3*base//8:
            z = (3*x-4*a-(x & -x)) % base
            if z >= base//2:
                half_shift.add((x+base//2, a, child-base//4))
    assert full_shift == {key: p for key, p in split.items()
                          if p in {(27, 12), (28, 13)} and key[2] >= base//4}
    assert half_shift == {(x, a, c) for (x, a, c), p in split.items()
                          if p == (29, 13) and base//8 <= c < base//4
                          and (x-4*a-(x & -x)) % base >= base//2}

    revised = {key: p for key, p in split.items() if p[1] > 13}
    partner = 13*base//2-3, 17*base//2-1, base-3
    assert revised[partner] == (28, 15)
    assert [key for key in revised if 13*base//2 <= key[0] < 7*base] == [
        (7*base-3, 9*base-1, base-3)]
    requests, active = check_automaton(base, split, moves, outputs)
    assert active % 2 == len(revised) % 2
    print(base.bit_length()+3, len(odd), len(split), len(full_shift), len(half_shift),
          len(revised), requests, active)
    return set(split.values())


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    print("m ordinary split full_pairs half_pairs revised children active")
    moves, outputs = machine()
    assert response_rank(moves, outputs) == 100
    assert set.union(*(compare(base, moves, outputs) for base in (32, 128, 512))) == MASK-OMITTED
    print("CPU seconds", round(process_time()-start, 4))
