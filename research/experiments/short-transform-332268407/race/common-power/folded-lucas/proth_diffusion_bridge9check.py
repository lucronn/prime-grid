"""Streamed positive and negative controls for the ZERO-mask 9G block."""

import subprocess
import sys
from functools import cache
from pathlib import Path
from tempfile import TemporaryDirectory
from time import process_time
from unittest.mock import patch

from flint import ctx

import proth_diffusion_normalize as aligned
from proth_diffusion_bands import monomials, radix_rows
from proth_diffusion_boundarycheck import N, SYMBOLS, repeated, transpose
from proth_diffusion_compose import apply, coordinates, minimize
from proth_diffusion_jointmask import ZERO
from proth_diffusion_slope import direct


EXP = N//2-3
CUT = 10
BYTES = 40


def high_columns():
    """Keep the prize length above the low word in both controls."""
    with patch.object(aligned, "SELECTED", ZERO), patch.object(aligned, "HEIGHT", 40):
        machine = aligned.initial(False)
        for depth in range(2):
            machine = aligned.digit(machine, depth, False)
    edges, finals = machine
    reverse = list(map(transpose, zip(*edges)))
    goal = sum(1 << i for i, f in enumerate(finals) if (f >> 1) & 1)
    states = []
    for sign in (0, 1):
        column = apply(apply(goal, reverse[0]), reverse[1-sign])
        column = repeated(column, reverse[sign], EXP+5-12)
        states.append((0, -sign, column))

    # At the split x/G has floor i and V/G has floor 160*G + p.
    for bit in reversed(range(12)):
        following = []
        for x, v, column in states:
            for symbol, matrix in enumerate(reverse):
                i, p = 2*x+symbol//2, 2*v+symbol % 2
                if not (9 >> bit) <= i <= (168 >> bit):
                    continue
                if not (-72 >> bit) <= p <= (2487 >> bit):
                    continue
                after = apply(column, matrix)
                if after:
                    following.append((i, p, after))
        states = following

    # The omitted low bits change floor(16*b/G) by at most eight.
    assert all(not 2552 <= p+8*i < 2560 for i, p, _ in states)
    columns = {(i, p): value for i, p, value in states if p+8*i < 2560}
    assert max(p-8*i+144 for i, p in columns) < 144
    return edges, columns


def witness(edges, columns):
    assert list(monomials(radix_rows(40)(18))) == [32, 40]
    assert 13 & ~45 == 0
    forward = list(zip(*edges))
    row = repeated(1, forward[2], 3)
    row = repeated(row, forward[3], EXP-3)
    assert (row & columns[22, 39]).bit_count() % 2 == 1
    print("Prize-scale active path y=b=14G-1")


def sum_first(edges, columns):
    """Sum the true bottom digit with leading binary weight 9G."""
    carries = [(0, 0, 1)]
    kernels = []
    for carry_x, carry_v, previous in carries:
        table = []
        for u, w in SYMBOLS:
            terms = []
            for d in range(previous+1):
                y = 2*u+d
                x = carry_x+y
                v = carry_v+2*w+8*y
                after = x//2, v//2, x % 2
                if after not in carries:
                    carries.append(after)
                terms.append((2*(x % 2)+v % 2, len(edges)*carries.index(after)))
            table.append(terms)
        for row in edges:
            signals = []
            for terms in table:
                signal = 0
                for symbol, offset in terms:
                    signal ^= row[symbol] << offset
                signals.append(signal)
            kernels.append(signals)

    # The coordinates read by this machine are u and 16W, W=2z-u.
    heads = {}
    for u in range(5):
        for w in range(16*u, 72):
            selectors = []
            for carry_x, carry_v, previous in carries:
                result = 0
                for d in range(160):
                    y = 2*u+d
                    i = 9+carry_x+y
                    p = carry_v+2*w+8*y-72
                    if not d & ~(2*i+previous):
                        result ^= columns.get((i, p), 0)
                selectors.append(result)
            if any(selectors):
                heads[u, w] = selectors

    outputs = []
    for pos in range(len(carries)):
        for i in range(len(edges)):
            outputs.append(sum(((values[pos] >> i) & 1) << k
                               for k, values in enumerate(heads.values())))
    basis, pivots = [], {}
    coordinates(1, basis, pivots)
    transitions = []
    for vector in basis:
        sums = [0]*4
        for idx in monomials(vector):
            for symbol, term in enumerate(kernels[idx]):
                sums[symbol] ^= term
        transitions.append([coordinates(value, basis, pivots) for value in sums])
    machine = minimize(transitions, [apply(v, outputs) for v in basis])
    return machine, list(heads)


def tables(machine, heads, length):
    """Prepare the two sides of each response pairing at the ten-bit cut."""
    rows, finals = machine
    assert len(rows) <= 8*BYTES
    forward = list(zip(*rows))
    reverse = list(map(transpose, forward))
    goals = {key: sum(1 << i for i, f in enumerate(finals) if (f >> j) & 1)
             for j, key in enumerate(heads)}

    @cache
    def prefix(bits, u, v):
        if not bits:
            return 1
        shift = bits-1
        mask = (1 << shift)-1
        row = prefix(shift, u & mask, v & mask)
        return apply(row, forward[2*(u >> shift)+(v >> shift)])

    @cache
    def suffix(bits, u, v):
        if not bits:
            return goals.get((u, v), 0)
        column = suffix(bits-1, u >> 1, v >> 1)
        return apply(column, reverse[2*(u & 1)+(v & 1)])

    left = b''.join(prefix(CUT, x, (4*s+x % 4) << 4).to_bytes(BYTES, sys.byteorder)
                    for x in range(1024) for s in range(16))
    prefix.cache_clear()
    limit = 9 << (length-1)
    right = b''.join(suffix(length-CUT, u, w).to_bytes(BYTES, sys.byteorder)
                     for u in range((limit+1023)//1024) for w in range(limit//64))
    suffix.cache_clear()
    return left+right


# A child row is a packed bitset in W. The final parent layer is streamed.
KERNEL = r"""
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <inttypes.h>

typedef struct { uint64_t word[5]; } Vector;

static Vector *read_table(size_t count) {
    Vector *result = calloc(count, sizeof(Vector));
    if (!result || fread(result, sizeof(Vector), count, stdin) != count)
        exit(2);
    return result;
}

int main(int argc, char **argv) {
    if (argc != 2) return 2;
    unsigned ell = atoi(argv[1]);
    if (ell < 10 || ell > 14) return 2;
    unsigned G = 1U << ell, maximum = 9*G/2;
    unsigned width = maximum/64;
    Vector *left = read_table(1024*16);
    Vector *right = read_table(((maximum+1023)/1024)*width);
    unsigned child_width = 1;
    uint64_t *child = calloc(1, sizeof(uint64_t));
    if (!child) return 3;
    child[0] = 1;
    uint64_t tested = 0, hits = 0;
    for (int level = ell-2; level >= 1; --level) {
        unsigned limit = 1+((maximum-1) >> (2*(level-1)));
        unsigned words = (limit+63)/64;
        uint64_t *parent = level == 1 ? NULL : calloc(limit*words, sizeof(uint64_t));
        uint64_t *row = calloc(child_width, sizeof(uint64_t));
        if (!row || (level > 1 && !parent)) return 3;
        for (unsigned x = 0; x < limit; ++x) {
            // Digit = (x mod 2) + 2*subset. The upper 9G is visible at every level.
            unsigned mask = x + ((9*G) >> level);
            unsigned half = x/2;
            unsigned cap = (limit-1-x)/4;
            unsigned count = cap/64+1;
            for (unsigned j = 0; j < count; ++j) row[j] = 0;
            // Only bits no higher than the leading bit of half are possible.
            unsigned subset = half ? mask & (UINT32_MAX >> __builtin_clz(half)) : 0;
            for (;;) {
                if (subset <= half) {
                    unsigned c = half-subset;
                    if (c > cap) break;
                    const uint64_t *source = child+c*child_width;
                    for (unsigned j = c/64; j < count; ++j) row[j] ^= source[j];
                }
                if (!subset) break;
                subset = (subset-1)&mask;
            }
            row[count-1] &= UINT64_MAX >> (63-(cap%64));
            for (unsigned j = 0; j < count; ++j) {
                for (uint64_t bits=row[j]; bits; bits &= bits-1) {
                    // W = x + 4*W_child for every legal first digit.
                    unsigned w = x+4*(64*j+__builtin_ctzll(bits));
                    if (level > 1) {
                        parent[x*words+w/64] |= UINT64_C(1) << (w%64);
                    } else {
                        const Vector *l = left+(x%1024)*16+(w%64)/4;
                        const Vector *r = right+(x/1024)*width+w/64;
                        uint64_t dot = 0;
                        for (unsigned k = 0; k < 5; ++k) dot ^= l->word[k]&r->word[k];
                        hits += __builtin_parityll(dot);
                        ++tested;
                    }
                }
            }
        }
        free(row);
        free(child);
        child = parent;
        child_width = words;
    }
    printf("%" PRIu64 " %" PRIu64 "\n", tested, hits);
    free(left);
    free(right);
    return 0;
}
"""


def replay():
    assert EXP == 166096398
    edges, columns = high_columns()
    witness(edges, columns)
    machine, heads = sum_first(edges, columns)
    print("Dimensions", len(edges), len(machine[0]))
    del columns
    with TemporaryDirectory() as folder:
        binary = str(Path(folder)/"tail")
        subprocess.run(["cc", "-O3", "-x", "c", "-", "-o", binary],
                       input=KERNEL.encode(), check=True)
        for length in (12, 14):
            data = tables(machine, heads, length)
            result = subprocess.check_output([binary, str(length)], input=data)
            tested, hits = map(int, result.split())
            counts = [len(direct(a*a+(4*a*c << (length+4))))
                      for c in (7, 9) for a in range(1, 16, 2)]
            print(length, tested, hits, counts, sum(counts) % 2)
            assert hits % 2 == sum(counts) % 2 == int(length == 14)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    replay()
    print("Python CPU seconds", round(process_time()-start, 4))
