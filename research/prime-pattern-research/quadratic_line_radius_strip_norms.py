"""A signed Gaussian norm orbit with small multipliers and exact address carries."""

from collections import Counter
from random import Random
from time import process_time

from quadratic_line_radius_bilateral import positive_parity
from quadratic_line_radius_rotation import reference, root
from quadratic_line_radius_strip_bits import draw
from quadratic_line_radius_strip_blocks import recover, tags23
from quadratic_line_radius_strip_repair import word


def orbit(X, coupled=True):
    """Yield one signed representative for each admissible real coordinate."""
    half = X//2
    inverses = {d: (pow(2*X, -1, d), pow(half, -1, d)) for d in (5, 65)}

    def normalize(u, w, d, address):
        ik, il = inverses[d]
        k = -u*ik % d
        k -= d*((u+2*X*k+d*X)//(2*d*X))
        ell = -w*il % d
        if coupled and (k-ell) % 2:
            ell += d
        ell -= 2*d*((w+half*ell)//(d*X))
        x = (u+2*X*k)//d
        v = (w+half*ell)//d
        change = 4*k*u+ell*w+X*(4*k*k)+X//4*ell*ell
        return x, v, address+change//(8*d*d)

    scale = 1+5*half
    state = normalize(-3*scale, 4*scale, 5, 25*(X//32))
    while True:
        yield state
        x, v, address = state
        state = normalize(-63*x-16*v, 16*x-63*v, 65, address)


def streamed(X):
    states = orbit(X)
    for _ in range(X//32):
        _, v, address = next(states)
        yield address, address+X//8-v//4


def lifted(X):
    for offset in (25, 39):
        for x in range(offset, X, 64):
            delta = 1+5*X-x*x
            y = root(delta//16, X//2)
            address = (16*y*y-delta)//(8*X)
            yield address, address+X//8-y


def contract(X, rows, weights):
    result = 0
    for left, right in rows(X):
        result ^= weights.get(left, 0) ^ weights.get(right, 0)
    return result


def audit(X, stats):
    table = bytearray(X//8)
    short = bytearray(X//8)
    states, wrong = orbit(X), orbit(X, False)
    first = None
    seen = set()
    for _ in range(X//32):
        state = next(states)
        if first is None:
            first = state
        x, v, address = state
        assert -X < x < X and x % 64 == 25 and 0 < v < X and v % 16 == 4
        assert x not in seen
        seen.add(x)
        for y, j in ((v, address), (v-X, address+X//8-v//4)):
            assert x*x+y*y == 1+X*(5+8*j) and j >= 0
            if j < len(table):
                table[j] ^= 1
                stats["clipped in"] += 1
                if y > 0:
                    short[j] ^= 1
        a, b, _ = next(wrong)
        stats["uncoupled bad norm"] += (a*a+b*b-1-5*X) % (8*X) != 0
    assert next(states) == first and table == reference(X, 16)
    stats["orbit length"] += len(seen)
    stats["addresses"] += len(table)
    stats["one lift errors"] += sum(t != s for t, s in zip(table, short))
    return table


def signed(X, rng, table, stats):
    Q = 7*17*11

    def label(j):
        y = (1+2*j+Q) % (2*Q)-Q
        return (X-1)**2-X*y*y

    roots = {p: {j for j in range(p) if label(j) % p == 0} for p in (7, 17)}
    tags = tags23(453)
    weights = {}
    direct = {}
    expected = 0
    for trial in range(3):
        flags = []
        for _ in range(6):
            base = draw(rng, roots, 11)
            stride = base[4]-base[0]
            bits = []
            for block, tag in enumerate(tags):
                for first in base[:4]:
                    value = label((first+block*stride) % Q)
                    stats["slots"] += 1
                    if value <= 0:
                        bits.append(0)
                        continue
                    address = (value-1-5*X)//(8*X)
                    if address not in direct:
                        direct[address] = positive_parity(value)
                        assert table[address] == direct[address]
                    weights[address] = weights.get(address, 0) ^ (tag << (7*trial))
                    bits.append(direct[address])
                    stats["positive slots"] += 1
            expected ^= word([t for t in tags for _ in range(4)], bits) << (7*trial)
            flags.append(bits)
        recover(flags, tags, 4, stats)
    stats["different addresses"] += len(weights)
    weights = {j: w for j, w in weights.items() if w}
    stats["nonzero weights"] += len(weights)
    return weights, expected


if __name__ == "__main__":
    rng = Random(65641)
    stats = Counter()
    for a in range(7, 20, 2):
        X = 1 << a
        table = audit(X, stats)
        if a in (11, 13, 15, 17):
            weights, expected = signed(X, rng, table, stats)
        else:
            weights = dict.fromkeys(range(X//8), 1)
            expected = sum(table) % 2
        times = []
        for method in (lifted, streamed):
            start = process_time()
            assert contract(X, method, weights) == expected
            times.append(round(1000*(process_time()-start), 3))
        print("height, rows, lift/orbit CPU ms", a, X//32, *times)
    print("checks", dict(stats))
    assert stats["uncoupled bad norm"] and stats["one lift errors"] and stats["found"]
