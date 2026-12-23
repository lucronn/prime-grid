"""Primitive theta coefficients and a digit-rank bound with a promised sieve."""
from collections import defaultdict
from math import gcd, isqrt, prod
from random import Random
from time import process_time

from flint import arb, ctx, fmpz, nmod_mat

from grid_octic import FIRST, LAST, R, STEP, value
from grid_octic_layers import END


def check_individual():
    """Positive primitive theta coefficients at actual polynomial controls."""
    for n in (value(4), value(-24), value(32), 52897):
        assert n % 336 == 145
        ordinary = primitive = 0
        for y in range(1, isqrt(n//3)+1):
            rest = n-3*y*y
            x = isqrt(rest)
            if x*x == rest:
                ordinary += 1
                primitive += gcd(x, y) == 1
        assert primitive % 2 == int(fmpz(n).is_prime())
        if n == 52897:
            assert (ordinary, primitive) == (3, 2)
        print("N, positive pairs, primitive pairs", n, ordinary, primitive)


def primitive_table(k, width):
    """Count positive coprime representations for every entry of a small window."""
    length = 1 << width
    start, step = 1+(39 << k), 42 << k
    top = step*length**2
    assert k >= 4 and k % 3 == 0 and top < 1 << (3*k)
    assert start % 48 == 1 and start % 7 == 5 and step % 336 == 0

    # Only x and y in a compatible pair of square classes can contribute.
    roots = defaultdict(list)
    for x in range(1, isqrt(top)+1):
        roots[x*x % step].append(x)
    counts = [[0]*(length//2) for _ in range(length)]
    for y in range(1, isqrt(top//3)+1):
        delta = 3*y*y
        for x in roots.get((start-delta) % step, ()):
            n = x*x+delta
            if top//2 < n < top and gcd(x, y) == 1:
                b, a = divmod((n-start)//step, length)
                counts[a][b-length//2] += 1
    return [[c % 2 for c in row] for row in counts]


def check_rectangles(table, start, step, sieve, auxiliary):
    """Sample row and column restrictions, then check the retained identities."""
    length = len(table)
    moduli = sieve+auxiliary
    assert len(moduli) == len(set(moduli))
    assert all(gcd(q, step) == 1 and fmpz(q).is_prime() for q in moduli)
    assert max(moduli) < start
    assert prod(auxiliary)*(1 << len(sieve)) < length
    rows = {q: [step*a % q for a in range(length)] for q in moduli}
    cols = {q: [(-start-step*length*b) % q for b in range(length//2, length)]
            for q in moduli}

    rng = Random(2147)
    best = visits = 0
    for _ in range(256):
        keep = {p: rng.getrandbits(p) for p in sieve}
        pairs = {q: rng.sample(range(q), 2) for q in auxiliary}
        retained = [a for a in range(length)
                    if all(keep[p] >> rows[p][a] & 1 for p in sieve)
                    and all(rows[q][a] in pairs[q] for q in auxiliary)]
        opposite = [b for b in range(length//2)
                    if all(not (keep[p] >> cols[p][b] & 1) for p in sieve)
                    and all(cols[q][b] in pairs[q] for q in auxiliary)]
        chosen = {}
        for a in retained:
            for b in opposite:
                visits += 1
                assert all(rows[p][a] != cols[p][b] for p in sieve)
                if table[a][b]:
                    word = tuple(rows[q][a] for q in auxiliary)
                    assert all(rows[q][a] != cols[q][b] for q in auxiliary)
                    chosen[word] = (a, b)
        for i, (a, _) in chosen.items():
            for j, (_, b) in chosen.items():
                assert table[a][b] == int(i == j)
        best = max(best, len(chosen))
    print("Auxiliary primes, rectangle entries, largest identity", auxiliary, visits, best)
    assert best == 1 << len(auxiliary)


def check(k, width):
    table = primitive_table(k, width)
    length = 1 << width
    start, step = 1+(39 << k), 42 << k
    sieve = (97, 103)
    hits = passed = 0
    for a, row in enumerate(table):
        for b, bit in enumerate(row, length//2):
            n = start+step*(a+length*b)
            alive = all(n % p for p in sieve)
            assert bit == int(fmpz(n).is_prime())
            assert not bit or alive
            hits += bit
            passed += alive
    rank = nmod_mat(table, 2).rank()
    assert rank <= min(hits, length//2)
    print("k, width, entries, sieve survivors, prime bits, rank",
          k, width, length**2//2, passed, hits, rank)
    if width == 9:
        check_rectangles(table, start, step, sieve, (5, 11))
        check_rectangles(table, start, step, (97,), (103,))


def bounds():
    """Full-scale inequalities by exponents and certified ball arithmetic."""
    k, width = 3*R+3, 103_810_293
    assert k == 124_572_225 and k % 3 == 0 and R % 3 == 0
    assert FIRST % STEP == 11 and STEP == 14
    assert value(pow(2, R, 7)*FIRST) % 7 == 5
    assert all(value(t) % 3 == 1 for t in range(3))
    assert (1+39*pow(2, k, 336)) % 336 == 145
    assert 42*pow(2, k, 336) % 336 == 0
    assert k+2*width+6 < 3*k
    # Compare the entire window with the polynomial's endpoint bounds.
    shift = k+2*width-8*R
    assert 28*FIRST**8 < 21 << shift and 42 << shift < 16*LAST**8
    exponent = arb(42).log()+(k+2*width)*arb(2).log()
    low = (exponent-arb(2).log())/arb(10).log()
    high = exponent/arb(10).log()
    assert 100000001 < low < 100000002 < high < 100000003
    print("Window base-ten log endpoints", low, high)

    # Bennett, Martin, O'Bryant and Rechnitzer at modulus 48.
    size = 1 << 34
    lo, hi = arb(size//2).log(), arb(size).log()
    assert size//2 >= 8_000_000_000
    bracket = arb(1)/32-1/(160*hi)-1/(320*lo)
    auxiliary = 2_300_000
    assert bracket > arb(3)/100 and size*bracket/hi > 20_000_000 > auxiliary
    assert END < size//2 and k > 35
    sieve_size = 25_313_518
    assert (1+arb(END//48).log())/24 < 1
    slack = width-34*auxiliary-sieve_size
    assert slack == 296_775
    print("Auxiliary prime count lower bound, spare bits, rank exponent",
          size*bracket/hi, slack, auxiliary-10)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    check_individual()
    for args in ((9, 5), (12, 7), (12, 9)):
        check(*args)
    bounds()
    print("CPU seconds", round(process_time()-start, 3))
