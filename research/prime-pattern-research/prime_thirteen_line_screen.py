"""Compare early Mersenne screen survival on perfect 13-prime lines and nearby controls."""

from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from math import gcd, prod

import numpy as np

import mersenne
from prime_thirteen_directions import ROWS, prime, windows
from prime_thirteen_euler import euler_exclusions, hypothetical_supply
from structure import primes_through


WIDTH = 8192
LAST = 536_838_145
LIMIT = 4096
REPLICATES = 19_999
SMALL = prod(primes_through(43))


def match(p, used):
    for distance in range(4, WIDTH, 4):
        for c in (p-distance, p+distance):
            if c//WIDTH != p//WIDTH or c in used or not mersenne.FIRST <= c <= LAST:
                continue
            if prime(c) and (c % 4 == 1 or not prime(2*c+1)):
                return c
    raise ValueError(f"No matched control for {p}")


def prepare():
    lines = [tuple(a+i*s for i in ROWS) for a, s in windows()]
    sites = set().union(*lines)
    large = {p for p in sites if p >= mersenne.FIRST}
    assert len(large) == 1584 and all(prime(p) for p in large)
    eligible = large - euler_exclusions(large)
    centers = eligible & {line[6] for line in lines}
    used = sites.copy()
    pairs = {}
    frozen = sha256()
    for p in sorted(eligible):
        c = match(p, used)
        used.add(c)
        pairs[p] = c
        frozen.update(f"{p},{c}\n".encode("ascii"))
    assert (len(pairs), len(centers)) == (1537, 119)
    print("Pairs, centers, largest distance, digest", len(pairs), len(centers),
          max(abs(p-c) for p, c in pairs.items()), frozen.hexdigest())
    return lines, pairs, centers


def groups(lines, pairs):
    """Link overlapping windows and all pairs in a common matching block."""
    graph = defaultdict(set)
    for line in lines:
        for p in line:
            graph[p].add(line[0])
            graph[line[0]].add(p)
    for p in pairs:
        block = -(p//WIDTH)
        graph[p].add(block)
        graph[block].add(p)
    seen = set()
    for p in pairs:
        if p in seen:
            continue
        component = set()
        todo = [p]
        while todo:
            node = todo.pop()
            if node not in component:
                component.add(node)
                todo.extend(graph[node])
        seen.update(component)
        yield component.intersection(pairs)


def first_hit(p):
    # For prime p every prime divisor of 2^p-1 is at least 2p+1.
    # The entire screen is below (2p+1)^2, so a divisor found here is prime.
    assert 2*LIMIT*p+1 < 2**42 < (2*p+1)**2
    for k in range(2, LIMIT+1):
        q = 2*k*p+1
        if gcd(q, SMALL) == 1 and pow(2, p, q) == 1:
            assert prime(q)
            return k
    return 0


def compare(components, results):
    counts = np.array([[sum(results[p][j] == 0 for p in group) for j in (0, 1)]
                       for group in components])
    difference = counts[:, 0]-counts[:, 1]
    print("Groups, largest, survival ratio", len(components), max(map(len, components)),
          counts[:, 0].sum()/counts[:, 1].sum())
    rng = np.random.default_rng(202612231912)
    chunks = [min(512, REPLICATES-i) for i in range(0, REPLICATES, 512)]
    tail = 0
    for size in chunks:
        flips = 2*rng.integers(0, 2, size=(size, len(components)))-1
        tail += np.count_nonzero(flips @ difference >= difference.sum())
    ratios = []
    for size in chunks:
        indices = rng.integers(0, len(components), size=(size, len(components)))
        a, b = counts[indices].sum(axis=1).T
        assert np.all(b > 0)
        ratios.extend(a/b)
    print("Upper tail, 95% interval", (tail+1)/(REPLICATES+1), np.quantile(ratios, [.025, .975]))


def screen(lines, pairs, centers):
    results = {}
    digest = sha256()
    for p, c in pairs.items():
        a, b = first_hit(p), first_hit(c)
        results[p] = a, b
        digest.update(f"{p},{c},{a},{b}\n".encode("ascii"))
    print("First-hit digest", digest.hexdigest())
    for name, cohort in (("all", pairs.keys()), ("middle", centers)):
        passing = {p for p in cohort if not results[p][0]}
        controls = {p for p in cohort if not results[p][1]}
        print(name, "both, line only, control only, neither", len(passing & controls),
              len(passing-controls), len(controls-passing), len(cohort-(passing | controls)))
        print("Line and control passes", len(passing), len(controls))
        hypothetical_supply(passing)
    components = list(groups(lines, pairs))
    assert sum(map(len, components)) == len(pairs)
    compare(components, results)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable screen checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--screen", action="store_true")
    args = parser.parse_args()
    inputs = prepare()
    if args.screen:
        screen(*inputs)
