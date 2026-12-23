"""Cancel fifth-window and low-weight terms by summing upper costs before elimination."""

from functools import cache
from math import isqrt
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_bands import monomials, radix_rows
from proth_diffusion_bridge import certificates
from proth_diffusion_compose import apply
from proth_diffusion_core import KEYS, ODDS
from proth_diffusion_corecheck import constant_term
from proth_diffusion_recode import (
    STATES, children, combine, impose, parity, reduce_row, select, selectors, short_labels,
)
from proth_diffusion_shiftfree import CAP, PRIMES, RAW, initial, raw_table
from proth_diffusion_squares import fold, unresolved
from proth_diffusion_windows import index, normalized, transition


SOLUTION = int(
    "7166cfdc055ea04c2279306a00615e975564948069a1a6103190c6c0085958a0"
    "87ce91e403a8ef67857eb71ea3a1d65f58ce4146d8836aaf435b6408be231bd8", 16,
)


def groups():
    """Six zero steps absorb the common factor 64, leaving 23 input rows."""
    states = [(*key, d) for key in KEYS for d in range(82)]
    ids = {state: i for i, state in enumerate(states)}
    edges = [combine(1 << ids[child] for child in children(*state)) for state in states]
    rows = [1 << i for i in range(len(states))]
    for _ in range(6):
        rows = normalized(apply(row, edges) for row in rows)
    regular = [[states[i] for i in monomials(row)] for row in rows]
    assert len(regular) == 23 and all(s[-1] <= 18 for group in regular for s in group)

    # If the residual cost is below one block, its leading one can be in nine places.
    zero, one = transition(0), transition(1)
    leading = [apply(combine(1 << index(*s) for s in group), one) for group in regular]
    all_rows = []
    for _ in range(9):
        all_rows.extend(leading)
        leading = [apply(row, zero) for row in leading]
    partial = [[STATES[i] for i in monomials(row)] for row in normalized(all_rows)]
    assert len(partial) == 15
    return regular, partial


def solve():
    """Solve the 512-variable raw equations in order of increasing u+i."""
    value = raw_table()
    target, equations = initial()
    regular, partial = groups()

    @cache
    def response(n, q, k, e, d):
        if n == 0:
            return value(q, k, e, d)
        return combine(response(n-1, *child) for child in children(q, k, e, d))

    def column(n, p, basis):
        return tuple(combine(response(n, q, k, e, d+p) for q, k, e, d in group)
                     for group in basis)

    selected = selectors()
    words = [column(5, v, selected) for v in range(2049)]
    fifth = short_labels(1024, words)
    pending = unresolved(fifth, 5, PRIMES)
    assert len(equations) == 83 and len(pending) == 126
    impose(equations, pending.values())
    assert len(equations) == 208

    @cache
    def high(p, small):
        return column(6, p, partial if small else regular)

    costs = radix_rows(2048)
    for weight in range(99):
        previous = equations.copy()
        for u in range(weight+1):
            i = weight-u
            rows = [high(2*v+i, i == 0) for v in monomials(costs(u)) if 2*v+i <= 4096]
            impose(equations, (combine(values) for values in zip(*rows, strict=True)))
        if weight in (97, 98):
            print("Last included u+i and rank", weight, len(equations))
    costs.cache_clear()
    high.cache_clear()
    response.cache_clear()

    assert len(equations) == 512 and not reduce_row(equations, target)
    assert len(previous) == 511
    mask = select(previous, target)
    assert mask == SOLUTION and mask.bit_count() == 230
    ordinary = {key: 1 for key, row in fifth.items() if parity(mask & row)}
    assert len(ordinary) == 3925 and len(fold(ordinary, 5)) == 766
    assert not unresolved(ordinary, 5, PRIMES)
    empty = sum(h == 2*isqrt(h//2)**2 for (a, h), bit in RAW.items() if mask & bit)
    code = sum(parity(mask & row) << i for i, row in enumerate(words[0]))
    assert code == 0xfc and empty % 2
    print("Raw terms, empty terms, zero code, odd labels", mask.bit_count(), empty,
          hex(code), len(ordinary))
    return mask, code


def zero_weight(code):
    """Evaluate the nonempty contributions for u=0 using the signed first bit."""
    total = 0
    for x in (0, 1, 3):
        bits = 0
        for i in (0, 1):
            for j in (0, 1):
                q = j+2*x
                p = i+2*q
                sigma = p & -p
                if not sigma or (sigma.bit_length()-1) % 2:
                    continue
                d = (4*(i+4*j+16*x)-p+sigma)//2
                bits ^= sum(constant_term(q, i, 0, d, a) << l for l, a in enumerate(ODDS))
        assert bits == {0: 0x44, 1: 0x80, 3: 0}[x]
        total ^= bits
    assert total == 0xc4 and parity(code & total) == 1
    print("u=0 response", hex(total), parity(code & total))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    assert CAP == 64 and len(PRIMES) == 383
    assert all(fmpz(p).is_prime() for p in PRIMES)
    certificates()
    mask, code = solve()
    zero_weight(code)
    print("CPU seconds", round(process_time()-start, 4))
