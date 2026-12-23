"""Exact small-divisor census for the two axes sharing powers of two."""

from collections import defaultdict
from hashlib import sha256
from heapq import nsmallest
from math import gcd, prod

from flint import fmpz

from gfn_discovery_odd_189_screen import prefixes, shared_pairs
from gfn_discovery_smooth_twist import K, WIDTH, axis, bounds
from structure import progression_primes


LEFT = (2, 7, 17)
RIGHT = (2, 5, 11, 13)
L = 1 << K
AXES = {
    LEFT: "c897bfe0ed5a088b701d4c2f2cf2f23cb75e4d9336d683cdc727bf701f4e1c71",
    RIGHT: "25e8400407b09a014b18f516ed282603cdda970ad6fb4ead70c356ceac14d8d0",
}
MASK = "265bf441a6e4bfcf780e034f7131cafeb959c49007b0acc40b908ddf77888a33"


def right_axis():
    low, high = bounds(K)
    for a in range(1, high.bit_length()):
        v = 5**a
        if v*11*13*2 >= high:
            break
        for b in range(1, high.bit_length()):
            w = v*11**b
            if w*13*2 >= high:
                break
            odd = w
            for c in range(1, high.bit_length()):
                odd *= 13
                if odd*2 >= high:
                    break
                if gcd(a, b, c) != 1:
                    continue
                shift = high.bit_length()-odd.bit_length()
                if odd << shift >= high:
                    shift -= 1
                if odd << shift >= low:
                    assert shift > 0 and odd << shift < high <= odd << (shift+1)
                    yield odd << shift, (shift, a, b, c)


def selected():
    low, high = bounds(K)
    assert high <= 2*low
    x = axis(LEFT, K)[:WIDTH]
    y = nsmallest(WIDTH, right_axis())
    for primes, rows in ((LEFT, x), (RIGHT, y)):
        assert len(rows) == len({z >> v[0] for z, v in rows}) == WIDTH
        for z, exponents in rows:
            assert prod(p**e for p, e in zip(primes, exponents, strict=True)) == z
            assert low <= z < high and z % 2 == 0 and z % 3
            assert gcd(*(exponents if primes == LEFT else exponents[1:])) == 1
        digest = sha256(b"".join(z.to_bytes(40, "little") for z, _ in rows)).hexdigest()
        assert digest == AXES[primes]
        print("Axis, min, max, digest", primes, rows[0], rows[-1], digest)
    return x, y


def assembly(rows, primes, inverse):
    """Use one squaring ladder per basis prime, then share binary components."""
    q = (25 << 78)+1
    assert fmpz(q).is_prime()
    table = {}
    ladders = 0
    for p, powers in zip(primes, zip(*(v for _, v in rows)), strict=True):
        seed = pow(p, -1, q) if inverse else p
        for _ in range(K):
            seed = seed*seed % q
        ladders += K
        table[p] = seed
        for j in range(1, max(powers).bit_length()):
            w = p**(1 << (j-1))
            table[w*w] = table[w]*table[w] % q
            ladders += 1
    inputs = []
    for z, exponents in rows:
        factors = sorted(p**(1 << j) for p, e in zip(primes, exponents, strict=True)
                         for j in range(e.bit_length()) if e >> j & 1)
        assert prod(factors) == z
        inputs.append(factors)
    for graph in (prefixes, shared_pairs):
        values = table.copy()
        for a, b in graph(inputs):
            if a*b not in values:
                values[a*b] = values[a]*values[b] % q
        for z, _ in rows:
            assert values[z] == pow(z, -L if inverse else L, q)
        print("Primes, inverse, ladders, graph, products excluding conversions/inversion",
              primes, inverse, ladders, graph.__name__, ladders+len(values)-len(table))


def screen(x, y):
    step = 2*L
    primes = progression_primes(step, (1 << 32)-1)
    assert primes == [q for q in range(step+1, 1 << 32, step) if fmpz(q).is_prime()]
    live = [(1 << WIDTH)-1]*WIDTH
    hits = 0
    for q in primes:
        targets = defaultdict(int)
        for j, (z, _) in enumerate(y):
            targets[-pow(z, -L, q) % q] |= 1 << j
        for i, (z, _) in enumerate(x):
            mask = targets.get(pow(z, L, q), 0)
            live[i] &= ~mask
            hits += mask.bit_count()
            while mask:
                j = (mask & -mask).bit_length()-1
                assert pow(z*y[j][0], L, q) == q-1
                mask &= mask-1
    diagonal = 0
    for i, row in enumerate(live):
        z = x[i][0]*y[i][0]
        allowed = all(pow(z, L, q) != q-1 for q in primes)
        assert (row >> i & 1) == allowed
        diagonal += allowed
    count = sum(map(int.bit_count, live))
    digest = sha256(b"".join(row.to_bytes((WIDTH+7)//8, "little") for row in live)).hexdigest()
    assert (len(primes), hits, count, diagonal, digest) == (401, 2_954_077, 4_712_748, 1783, MASK)
    print("Primes, hits, unique deletions, survivors, diagonal, mask digest",
          len(primes), hits, WIDTH**2-count, count, diagonal, digest)
    print("Projected count at 80.773, nominal gate", count*28.8/80.773,
          count*28800 >= 1_619_814*80773)
    return live


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the grid checks")
    x, y = selected()
    assembly(x, LEFT, False)
    assembly(y, RIGHT, True)
    screen(x, y)
