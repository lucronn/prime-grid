"""Test a symmetric diffusion on the near-idempotents of odd moduli."""

from itertools import product
from math import comb, gcd, isqrt, prod
from random import Random
from time import process_time

from flint import ctx, fmpz
from proth_diffusion_fareypool import FIRST, SIZE, U

GRID = [(1, [11, 13, 15, 17]), (7, [7, 9, 11]), (13, [5, 7, 9])]
SESSIONS = 4096
STEPS = 32


def band(n, radius):
    """Map w = 2x-1 to the integer 1+4r, keeping only cold states."""
    states = {}
    for x in range(n):
        r = x*(x-1) % n
        if r > n//2:
            r -= n
        if abs(r) <= radius:
            states[(2*x-1) % n] = 1+4*r
    return states


def transitions(n, states):
    half = pow(2, -1, n)
    third = pow(3, -1, n)
    graph = {}
    for w in states:
        moves = (-w, w-2, w+2, 2*w-1, 2*w+1, (w-1)*half, (w+1)*half,
                 w*3, w*third)
        proposals = [v % n for v in moves]
        graph[w] = [v if v in states else w for v in proposals]
    for w, edges in graph.items():
        for v in set(edges):
            assert edges.count(v) == graph[v].count(w)
    return graph


def component(graph, seed):
    seen = {seed}
    queue = [seed]
    for w in queue:
        for v in graph[w]:
            if v not in seen:
                seen.add(v)
                queue.append(v)
    return seen


def factor(n, w, d):
    if d < 0:
        return None
    j = isqrt(d)
    if j*j != d:
        return None
    g = gcd(w-j, n)
    if 1 < g < n:
        assert n % g == 0
        return g
    return None


def examine(n, rng):
    radius = ((isqrt(n-1)-1)//5-1)//4
    assert (5*(1+4*radius)+1)**2 < n <= (5*(5+4*radius)+1)**2
    states = band(n, radius)
    graph = transitions(n, states)
    targets = {w for w, d in states.items() if d == 1 and w not in (1, n-1)}
    assert len(targets) == 2**len(fmpz(n).factor())-2
    reachable = set()
    for seed in sorted(targets):
        if seed in reachable:
            continue
        expected = set()
        j = 1
        while j*j <= 1+4*radius:
            for sign in [-1, 1]:
                v = sign*j*seed % n
                assert states[v] == j*j
                expected.add(v)
                while states[v] > 1:
                    v = graph[v][8]
                assert v in targets
            j *= 3
        assert component(graph, seed) == expected
        reachable.update(expected)
    instant = {w for w, d in states.items() if factor(n, w, d)}
    assert reachable <= instant
    starts = sorted(states)
    hit = direct = possible = 0
    for _ in range(SESSIONS):
        w = rng.choice(starts)
        direct += w in instant
        possible += w in reachable
        seen = w in targets
        for _ in range(STEPS):
            w = rng.choice(graph[w])
            seen |= w in targets
        hit += seen
    assert hit <= possible <= direct
    result = (n, len(states), len(targets), len(reachable), len(instant),
              possible, hit, direct)
    print(n, radius, *result[1:])
    return result


def fractional_moves():
    """Explore the full bounded fractional linear graph from known mixed roots."""
    height = 3
    small = 2*height**2+height
    coefficients = range(-height, height+1)
    maps = [(a, b, c, d) for a, b, c, d in product(coefficients, repeat=4)
            if a*d != b*c]
    radius = 60
    cap = 1+4*radius
    mixed = tests = edges = nonlinear = 0
    for powers in [(23, 2**61-1), (31**2, 2**61-1), (29, 37, 2**61-1)]:
        n = prod(powers)
        assert n > 64*height**4*cap**4
        assert min(p for p, _ in fmpz(n).factor()) > small
        basis = [(n//q)*pow(n//q, -1, q) for q in powers]
        points = [sum(s*t for s, t in zip(signs, basis)) % n
                  for signs in product((-1, 1), repeat=len(powers))]
        queue = [w for w in points if w not in (1, n-1)]
        scales = {w: 1 for w in queue}
        inv4 = pow(4, -1, n)
        for w in queue:
            for a, b, c, d in maps:
                tests += 1
                denom = (c*w+d) % n
                if gcd(denom, n) != 1:
                    continue
                v = (a*w+b)*pow(denom, -1, n) % n
                r = (v*v-1)*inv4 % n
                if r > n//2:
                    r -= n
                if abs(r) > radius:
                    continue
                edges += 1
                assert factor(n, v, 1+4*r)
                j = isqrt(1+4*r)
                assert gcd(j, n) == 1
                if c:
                    nonlinear += 1
                    assert max(scales[w], j) <= small
                else:
                    assert b == 0 and abs(a)*scales[w] == abs(d)*j
                if v not in scales:
                    queue.append(v)
                    scales[v] = j
        mixed += len(queue)
    assert nonlinear > 0
    print("fractional linear states, trials, admitted, nonaffine", mixed, tests, edges, nonlinear)


def large_case():
    m = 2*U+1
    bits = 166_096_380
    width = 1 << 16
    assert (1 << 28) < 29*FIRST**2 < 29*(FIRST+6*(SIZE-1))**2 < (1 << 63)
    # (3 H^2 D)^2, where D = 1+4R < 2^(bits+3).
    assert 4+4*16+2*(bits+3) < m+28
    length_bits = bits//2
    max_factors = (m+63)//24
    # Each prime removes at most L/2^24+1 of L consecutive odd numbers.
    assert max_factors*((1 << 16)+1)*8 < 7*(1 << 40)
    # Bound all possible positive smooth scales without computing any large n.
    primes = sum(fmpz(p).is_prime() for p in range(2, width+1))
    exponent_bits = (length_bits+1).bit_length()
    saving = length_bits-3-exponent_bits*primes
    print("factor bound, primes, bits per exponent, probability exponent",
          max_factors, primes, exponent_bits, saving)
    sharp = length_bits-3-comb(length_bits+1+primes, primes).bit_length()
    print("sharper probability exponent", sharp)
    bits = 83_048_188
    height = 1 << 11
    assert 6+4*11+4*(bits+3) < m+28
    assert 2*height**2+height < 1 << 24
    primes = sum(fmpz(p).is_prime() for p in range(2, height+1))
    exponent_bits = (bits//2+1).bit_length()
    saving = bits//2-3-24-exponent_bits*primes
    print("fractional linear primes, bits per exponent, probability exponent",
          primes, exponent_bits, saving)


def main():
    ctx.threads = 1
    start = process_time()
    rng = Random(2026121797)
    results = []
    print("n R band roots reachable direct possible32 hit32 direct32")
    for s, powers in GRID:
        for m in powers:
            results.append(examine(1+(29*s*s << m), rng))
    print("sum excluding R", *(sum(col) for col in zip(*results)))
    # Outside the size hypothesis, a translated edge can enter the component.
    example = band(91, 2)
    graph = transitions(91, example)
    assert 10 in graph[64] and 19 in graph[10] and example[19] == -3
    fractional_moves()
    large_case()
    print("internal CPU seconds", round(process_time()-start, 5))


if __name__ == "__main__":
    main()
