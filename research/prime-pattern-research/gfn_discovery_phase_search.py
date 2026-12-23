"""Reduce the root inventory of a fixed-product phase-search witness on stdin."""

from collections import Counter
from random import Random
import sys


ORDER = 1 << 18


def polish(k, phases, rng):
    n = 1 << k
    end = (k-1)*n//2
    assert len(phases) == end
    phases.append(0)
    graph = [[] for _ in phases]
    tables = [Counter() for _ in range(k)]
    prev = [end]*n
    for level in range(k):
        stride = n >> (level+1)
        dest = [None]*n
        for pair in range(n//2):
            group, t = divmod(pair, stride)
            h = int(f"{group:0{level}b}"[::-1], 2)
            exponent = stride+h*(ORDER >> level)
            i = 2*group*stride+t
            v = end if stride == 1 else level*(n//2)+pair
            dest[i] = dest[i+stride] = v
            for source, weight in ((prev[i], 0), (prev[i+stride], exponent)):
                graph[source].append((v, weight, level, -1))
                graph[v].append((source, weight, level, 1))
                tables[level][(phases[v]+weight-phases[source]) % ORDER] += 1
        prev = dest

    def counts():
        trivial = sum(table[0] for table in tables)
        roots = sum(len(table)-(0 in table) for table in tables)
        return n*k-trivial, roots

    def labels(incident, z):
        return [(level, (sign*(z-phases[w])+weight) % ORDER)
                for w, weight, level, sign in incident]

    def score(incident, z):
        used = [(i, a) for i, a in labels(incident, z) if a]
        missing = sum(a not in tables[i] for i, a in set(used))
        return len(used), missing, rng.random()

    original = counts()
    order = list(range(end))
    for _ in range(20):
        rng.shuffle(order)
        for v in order:
            incident = graph[v]
            for i, a in labels(incident, phases[v]):
                tables[i][a] -= 1
                if not tables[i][a]:
                    del tables[i][a]
            choices = [(phases[w]-sign*b) % ORDER for w, b, _, sign in incident]
            choices.append(phases[v])
            phases[v] = min(choices, key=lambda z: score(incident, z))
            for i, a in labels(incident, phases[v]):
                tables[i][a] += 1
    revised = counts()
    assert revised <= original
    phases.pop()
    print("k", k, "products, layer-distinct roots", original, "to", revised, file=sys.stderr)
    return revised


def replay(k, phases, modulus):
    """Transfer to the actual start and check both parity subproblems by wire."""
    n = 1 << k
    spacing = 2*ORDER//n
    prev = [0]*n
    costs = [0, 0]
    for level in range(k):
        stride = n >> (level+1)
        for i in range(n):
            if i & stride:
                continue
            group = i//(2*stride)
            offset = i % stride
            pair = group*stride+offset
            z = phases[level*(n//2)+pair] if stride > 1 else 0
            a = (offset-z) % spacing
            assert a < n
            b = (z-offset+a)//spacing
            moved = (offset-a+b*(2*modulus//n)) % modulus
            h = int(f"{group:0{level}b}"[::-1], 2)
            root = stride+h*(modulus >> level)
            costs[i%2] += moved != prev[i]
            costs[(i+stride)%2] += (moved+root) % modulus != prev[i+stride]
            prev[i] = prev[i+stride] = moved
    assert not any(prev)
    return costs


def main():
    if not __debug__:
        raise RuntimeError("enable schedule checks")
    for header in sys.stdin:
        keys = header.split()
        k = int(keys[1])
        assert 4 <= k <= 9
        words = [int(x) for _ in range(k-1) for x in next(sys.stdin).split()]
        assert replay(k, words, ORDER) == [int(keys[3]), int(keys[5])]
        products, _ = polish(k, words, Random(20261221))
        even, odd = replay(k, words, ORDER)
        assert even+odd == products <= int(keys[7])
        for d in range(k, 18):
            assert sum(replay(k, words, 1 << d)) <= products
        width = 1 << (k-1)
        print("levels", k, "even", even, "odd", odd, "total", products, "of", width*k)
        for i in range(0, len(words), width):
            print(*words[i:i+width])


if __name__ == "__main__":
    main()
