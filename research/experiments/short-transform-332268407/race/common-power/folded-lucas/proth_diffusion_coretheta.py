"""Certify growth of the odd upper labels after XOR in the small-cost window."""

from functools import cache
from math import isqrt
from time import process_time

from flint import ctx

from proth_diffusion_bands import monomials, radix_rows
from proth_diffusion_core import KEYS, ODDS, add_layer, shifts, signature, terminal
from proth_diffusion_scalar import multiply, power, square, times


@cache
def decoder():
    vectors = {(0,)*len(KEYS): 0}
    for i, a in enumerate(ODDS):
        column = signature(a)
        for state, mask in list(vectors.items()):
            key = tuple(x ^ y for x, y in zip(state, column, strict=True))
            assert key not in vectors
            vectors[key] = mask | (1 << i)
    return vectors


@cache
def initial(h):
    return tuple(terminal(*key, h, 0) for key in KEYS)


@cache
def step(state, bit):
    rows = add_layer(dict(zip(KEYS, state, strict=True)), 2, 18+bit, 0)
    return tuple(rows[key] >> bit for key in KEYS)


@cache
def project(state):
    """Suffix has a final one bit and then ten zeros as in the core formula."""
    state = step(state, 1)
    for _ in range(10):
        state = step(state, 0)
    mask = decoder()[state]
    return (mask ^ (mask >> 1)) & 0x55


def reachable(h):
    """At h=32 also keep a saturated count of zeros in the suffix."""
    start = initial(h), 0
    frontier = [start]
    seen = {start}
    while frontier:
        state, count = frontier.pop()
        if h < 11 or count == 5:
            assert project(state) == 0
        for bit in (0, 1):
            zeros = min(count+1-bit, 5) if h == 32 else 0
            child = step(state, bit), zeros
            if child not in seen:
                seen.add(child)
                frontier.append(child)
    return len(seen)


def extremal():
    """Four leading zeros followed by an arbitrary positive number of ones."""
    state = initial(32)
    for _ in range(4):
        state = step(state, 0)
    seen = set()
    while state not in seen:
        seen.add(state)
        assert project(state) == 0x55
        state = step(state, 1)
    return len(seen)


def controls(j):
    """Expand each projected odd Laurent polynomial at small widths."""
    k = 2*j-5
    size = 1 << j
    limit = 40 << k
    states = [initial(h) for h in range(40)]
    for _ in range(k-1):
        states = [step(state, bit) for state in states for bit in (0, 1)]
    columns = [project(state) for state in states]
    selectors = [sum(1 << (2*i+1) for i, value in enumerate(columns) if value >> b & 1)
                 for b in range(0, 8, 2)]
    first = [None]*4
    polynomials = [0]*4
    row = radix_rows(limit)
    for u in range(1, limit+1, 2):
        paths = row(u)
        if not paths:
            continue
        # z^limit (z + z^-1)^u = z^(limit-u) (1+z^2)^u.
        term = 1 << (limit-u)
        for b in monomials(u):
            term ^= term << (2 << b)
        for i, selector in enumerate(selectors):
            if (paths & selector).bit_count() % 2:
                if first[i] is None:
                    first[i] = u
                polynomials[i] ^= term
    positive = [(p >> (limit+1)).bit_count() for p in polynomials]
    assert set(first) == {size+size//8-3}
    assert min(positive) >= size//16
    print("j, first odd weight, positive projected counts", j, first, positive)


def local_ratio(limit, width):
    """Coefficients through y^(width-1) of the regular factor at w=Q(1+y)."""
    top = [0]*width
    bottom = [0]*width
    top[0] = 1
    for r in range(1, isqrt(limit//2)+1):
        for j in (r, -r):
            for index in range(width):
                if not index & ~j:
                    top[index] ^= 1 << (2*r*r)
    for r in range(isqrt(limit//2)+1):
        for j in range(-r, r+1):
            for index in range(width):
                if not index & ~j:
                    bottom[index] ^= 1 << (2*r*(r+1))
    size = limit+1
    inverse = power(bottom[0], -1, size)
    ratio = []
    for i, value in enumerate(top):
        for j, previous in enumerate(ratio):
            value ^= multiply(previous, bottom[i-j], size)
        ratio.append(multiply(value, inverse, size))
    return ratio


def divisor_column(b, t, local, bound):
    """Evaluate E_(bt)(Delta)^(1/b) using the positive odd divisor formula."""
    result = 0
    for d in range(1, isqrt((bound+t)//b)+1, 2):
        offset = b*d*d+d
        coefficient = 0
        for j in range(t):
            if not j & ~((t+d-2)//2):
                coefficient ^= local[t-1-j]
        term = square(coefficient)
        if t == 1:
            # Delta times the square of the regular leading coefficient equals Q.
            delta = sum(1 << (r*r) for r in range(1, isqrt(bound)+1, 2))
            assert multiply(term, delta, bound+1) == 2
        for n in range(offset, bound+t+1, 2*d):
            result ^= term << n
    assert not result % (1 << t)
    return (result >> t) % (1 << (bound+1))


def theta_controls(limit, width):
    """Compare independent digit columns with the Laurent pole calculation."""
    row = radix_rows(limit)
    columns = [0]*(limit+1)
    for u in range(1, limit+1):
        for c in shifts(u):
            columns[c] ^= row(u)
    delta = sum(1 << (r*r) for r in range(1, isqrt(limit)+1, 2))
    powers = [1]
    for _ in range(limit):
        powers.append(multiply(powers[-1], delta, limit+1))
    ratio = local_ratio(limit+width, width)
    local = [1]
    labels = comparisons = 0
    for t in range(1, width+1):
        local = times(local, ratio, limit+width+1, width-1)
        if t % 2 == 0:
            continue
        b = 1
        while b*t <= limit:
            bound = limit//b
            expected = 0
            for index in monomials(columns[b*t]):
                assert index % b == 0
                expected ^= powers[index//b]
            actual = divisor_column(b, t, local, bound)
            assert actual == expected % (1 << (bound+1)), (b, t)
            labels += 1
            comparisons += bound+1
            b *= 2
    print("Theta limit, odd part bound, labels, coefficients", limit, width, labels, comparisons)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    print("Closures at h=0..10", [reachable(h) for h in range(11)])
    print("Closure at h=32, extremal orbit", reachable(32), extremal())
    for j in (5, 6):
        controls(j)
    theta_controls(1024, 31)
    print("CPU seconds", round(process_time()-start, 4))
