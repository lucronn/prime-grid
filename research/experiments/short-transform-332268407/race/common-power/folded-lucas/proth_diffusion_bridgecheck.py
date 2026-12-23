"""Scaled low-word checks of the ZERO-mask exponent reduction."""

from functools import cache
from time import process_time
from unittest.mock import patch

from flint import ctx

import proth_diffusion_normalize as aligned
from proth_diffusion_boundarycheck import N, SYMBOLS, insert, repeated, transpose
from proth_diffusion_compose import apply, coordinates, minimize, monomials
from proth_diffusion_jointmask import ZERO
from proth_diffusion_slope import direct


def start():
    with patch.object(aligned, "SELECTED", ZERO), patch.object(aligned, "HEIGHT", 40):
        machine = aligned.initial(False)
        for depth in range(2):
            machine = aligned.digit(machine, depth, False)
    edges, finals = machine
    reverse = list(map(transpose, zip(*edges)))

    @cache
    def head(sign):
        high = 4-sign
        goal = sum(1 << i for i, f in enumerate(finals) if (f >> high) & 1)
        return repeated(goal, reverse[sign], N//2+1-10)

    @cache
    def top(x, v):
        # Keep the true upper run of zeroes or ones in V=8R^2+16b-8(R+y).
        assert 0 <= x < 1024 and -1024 <= v < 1024
        col = head(int(v < 0))
        for bit in reversed(range(10)):
            col = apply(col, reverse[2*((x >> bit) & 1)+((v >> bit) & 1)])
        return col

    return edges, top


def check_limit(edges, top, lengths):
    """Certify b-y<R for the scaled words, including all unused low pairs."""
    forward = list(zip(*edges))
    states = {(0, 0): {0: 1}}
    for length in range(1, max(lengths)+1):
        following = {}
        for (carry, borrow), basis in states.items():
            for y, b in SYMBOLS:
                high, v = divmod(carry+16*b-8*y, 2)
                key = high, int(y+borrow > b)
                for row in basis.values():
                    insert(following, key, apply(row, forward[2*y+v]))
        states = following
        if length in lengths:
            for (carry, borrow), basis in states.items():
                columns = {top(x, 16*b-8*x+carry)
                           for x in range(1, 33) for b in range(x+borrow, 32)}
                for col in columns:
                    assert all((row & col).bit_count() % 2 == 0 for row in basis.values())


def sum_first(edges, top):
    """Compose one digit in the chosen coordinates and close the reachable rows."""

    def step(carry_x, carry_v, c, w, r):
        x = 2*c+r
        v = 2*w+8*x
        return carry_x+x, carry_v+v

    carries = [(0, 0, 1)]
    kernels = []
    outputs = []
    heads = [(0, i) for i in range(8)]
    for carry_x, carry_v, previous in carries:
        table = []
        for c, w in SYMBOLS:
            choices = []
            for r in range(previous+1):
                x, v = step(carry_x, carry_v, c, w, r)
                after = x//2, v//2, x % 2
                if after not in carries:
                    carries.append(after)
                choices.append((2*(x % 2)+v % 2, len(edges)*carries.index(after)))
            table.append(choices)
        for row in edges:
            transitions = []
            for choices in table:
                out = 0
                for symbol, offset in choices:
                    out ^= row[symbol] << offset
                transitions.append(out)
            kernels.append(transitions)

        selectors = []
        for c, w in heads:
            selector = 0
            for r in range(32):
                x, v = step(carry_x, carry_v, c, w, r)
                if not r & ~(2*(x+1)+previous):
                    selector ^= top(x+1, v-8)
            selectors.append(selector)
        for i in range(len(edges)):
            outputs.append(sum(((selector >> i) & 1) << k
                               for k, selector in enumerate(selectors)))

    basis, pivots = [], {}
    coordinates(1, basis, pivots)
    transitions = []
    for vector in basis:
        sums = [0]*4
        for idx in monomials(vector):
            for symbol, term in enumerate(kernels[idx]):
                sums[symbol] ^= term
        transitions.append([coordinates(value, basis, pivots) for value in sums])
    return minimize(transitions, [apply(row, outputs) for row in basis])


def tails(limit):
    """D_u in W=2A-u, packed at index (W-u)/4, with W below limit."""
    children = []
    for u in range(limit):
        if u == 0:
            children.append(1)
            yield 0, 1
            continue
        # Digit = (u mod 2) + 2*s, s a submask excluding the top bit.
        s = u ^ (1 << (u.bit_length()-1))
        terms = 0
        low = max(0, u//2-limit//4+1)
        while s >= low:
            terms ^= children[u//2-s]
            if not s:
                break
            s = (s-1) & u
        terms &= (1 << ((limit-u+3)//4))-1
        if u < limit//4:
            small = terms & ((1 << ((limit//4-u+3)//4))-1)
            children.append(sum(1 << (u+4*j) for j in monomials(small)))
        yield u, terms


def literal(edges, top, length, u, w):
    """At length seven, enumerate the entire bottom digit with the added bit."""
    size = 1 << length
    forward = list(zip(*edges))
    result = 0
    for r in range(32*size-2*(u+w)):
        x = size+2*u+r
        if r & ~(2*x+1):
            continue
        v = 8*(2*u+r)+32*w-8*size
        state = 1
        for bit in range(length):
            state = apply(state, forward[2*((x >> bit) & 1)+((v >> bit) & 1)])
        result ^= (state & top(x >> length, v >> length)).bit_count() % 2
    return result


def check(machine, edges, top, length):
    rows, finals = machine
    forward = list(zip(*rows))
    reverse = list(map(transpose, forward))
    goals = [sum(1 << i for i, f in enumerate(finals) if (f >> j) & 1)
             for j in range(8)]
    cut = max(6, (length+3)//2)

    @cache
    def prefix(bits, u, v):
        if bits == 0:
            return 1
        shift = bits-1
        mask = (1 << shift)-1
        row = prefix(shift, u & mask, v & mask)
        return apply(row, forward[2*(u >> shift)+(v >> shift)])

    @cache
    def suffix(bits, u, v):
        if bits == 0:
            return goals[v]
        col = suffix(bits-1, u >> 1, v >> 1)
        return apply(col, reverse[2*(u & 1)+(v & 1)])

    mask = (1 << cut)-1
    high_count = 1 << (length+3-cut)
    low_count = 1 << (cut-4)
    tested = hits = 0
    for u, terms in tails(1 << (length-1)):
        if not u & mask:
            right = [suffix(length-cut, u >> cut, v) for v in range(high_count)]
        left = [prefix(cut, u & mask, v << 4) for v in range(u % 4, low_count, 4)]
        tested += terms.bit_count()
        for j in monomials(terms):
            w = u+4*j
            row = left[(w & (low_count-1)) >> 2]
            col = right[w >> (cut-4)]
            bit = (row & col).bit_count() & 1
            if length == 7:
                assert bit == literal(edges, top, length, u, w)
            hits += bit
    prefix.cache_clear()
    suffix.cache_clear()
    counts = [len(direct(a*a+(4*a << (length+4)))) for a in (1, 3, 5, 9, 11, 13, 15)]
    print(length, tested, hits, counts, sum(counts) % 2)
    if length >= 9:
        assert hits % 2 == sum(counts) % 2


if __name__ == "__main__":
    ctx.threads = 1
    begin = process_time()
    edges, top = start()
    lengths = (7, 9, 11, 13, 15)
    check_limit(edges, top, lengths)
    machine = sum_first(edges, top)
    print("Normalized and one further digit widths", len(edges), len(machine[0]))
    for length in lengths:
        check(machine, edges, top, length)
    print("CPU seconds", round(process_time()-begin, 4))
