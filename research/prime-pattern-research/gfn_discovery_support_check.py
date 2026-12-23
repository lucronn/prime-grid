"""Independent scalar replay of the base-support GFN experiment."""

from argparse import ArgumentParser
from array import array
from dataclasses import dataclass
from hashlib import sha256
from itertools import combinations, count, islice
from math import gcd, isqrt, prod
from struct import pack

from gmpy2 import jacobi, powmod
import numpy as np


PANELS = ((4, 262144, 159), (8, 314572, 318), (16, 393216, 635))
TAIL_CUTOFFS = (235000, 281000, 338000, 364000, 415000, 435000, 457000, 480000)
DEPTHS = (257, 2048, 4096)
TAIL_DEPTHS = (2048, 2560, 4096)
PAIRS = tuple(combinations(range(15), 2))


def small_primes():
    for value in range(2, 4097):
        if all(value % d for d in range(2, isqrt(value)+1)):
            yield value


PRIMES = tuple(small_primes())
ODD = tuple(r for r in PRIMES if 2 < r <= 47)
WITNESSES = PRIMES[2:]


def anchors(cutoff):
    for p in count(cutoff+1, 2):
        assert p % 2 and p < 4096**2
        for r in PRIMES:
            if r*r > p:
                yield p
                break
            if p % r == 0:
                break


@dataclass(frozen=True, slots=True)
class Row:
    core: int
    anchor: int
    depth: int
    priority: float


def axes(cutoff, seen_p, seen_u):
    stream = anchors(cutoff)
    for _ in range(40):
        ps = tuple(islice(stream, 32))
        first = -(-53_500_000_000 // ps[0])
        us = tuple(islice((u for u in count(first) if u % 3 and u % 16), 32))
        assert max(us) < min(ps) and seen_p.isdisjoint(ps) and seen_u.isdisjoint(us)
        seen_p.update(ps)
        seen_u.update(us)
        yield ps, us


def population(power, cutoff, bits, seen_p, seen_u, seen_cores, *, depths=DEPTHS, seed=None):
    bands = [prod(r for r in PRIMES if lo < r <= hi)
             for lo, hi in zip((1, *depths[:-1]), depths, strict=True)]
    rng = np.random.Generator(np.random.PCG64(20261221890+power if seed is None else seed))
    blocks = []
    for ps, us in axes(cutoff, seen_p, seen_u):
        rows = []
        for p in ps:
            for u in us:
                core = p*u
                priority = rng.random()
                assert core not in seen_cores
                seen_cores.add(core)
                n = (16*core)**power+1
                assert n.bit_length() == bits
                depth = 0
                for limit, primorial in zip(depths, bands, strict=True):
                    if gcd(n, primorial) != 1:
                        break
                    depth = limit
                if depth:
                    rows.append(Row(core, p, depth, priority))
        blocks.append(rows)
    return blocks


def features(core):
    base = 16*core
    values = (base, base-1, base+1, base*base+1)
    codes = [(core & -core).bit_length()-1]
    for r in ODD:
        for i, value in enumerate(values, 1):
            if value % r == 0:
                codes.append(i+4*(value % (r*r) == 0))
                break
        else:
            codes.append(0)
    assert len(codes) == 15
    return codes


def fit(blocks, positives):
    cells = [[[0, 0] for _ in range(81)] for _ in PAIRS]
    total = sum(map(len, blocks))
    for rows in blocks:
        for row in rows:
            values = features(row.core)
            hit = row.core in positives
            for table, (i, j) in zip(cells, PAIRS, strict=True):
                cell = table[9*values[i]+values[j]]
                cell[0] += 1
                cell[1] += hit
    return [[((total*h+128*len(positives)) << 30)//(total*(m+128))
             for m, h in table] for table in cells]


def score(core, tables):
    values = features(core)
    return sum(table[9*values[i]+values[j]] for table, (i, j) in zip(tables, PAIRS, strict=True))


def freeze(blocks, tables, *, tail=False):
    if tail:
        policies = (("tail", 2048, 2560), ("quarter", 2048, 4096))
    else:
        policies = ((257, 257, 2048), (2048, 2048, 4096))
    picks = {(key, name): array("Q") for key, _, _ in policies
             for name in ("rank", "uniform", "direct")}
    for rows in blocks:
        scores = {r.core: score(r.core, tables) for r in rows}
        for key, depth, extension in policies:
            pool = sorted((r for r in rows if r.depth >= depth), key=lambda r: r.priority)
            quota = len(pool)-len(pool)//16 if key == "tail" else len(pool)//4
            ordered = sorted(pool, key=lambda r: -scores[r.core])
            direct = [r for r in pool if r.depth >= extension]
            for label, sequence in (("rank", ordered), ("uniform", pool), ("direct", direct)):
                picks[key, label].extend(r.core for r in sequence[:quota])
    return picks


def prime(row, power):
    """Pocklington with only the two known prime powers 2^(4L) and p^L."""
    base = 16*row.core
    m = base**power
    n = m+1
    p = row.anchor
    known = (16*p)**power
    assert m % known == 0 and known**2 > n
    # Choose independently of the training program's base-three Euler test.
    for a in WITNESSES:
        if jacobi(a, n) != -1:
            continue
        if powmod(a, m//2, n) != n-1:
            return False
        # The first congruence proves the condition at 2 and a^m = 1.
        if gcd(int(powmod(a, m//p, n))-1, n) == 1:
            return True
    raise ArithmeticError("unresolved predecessor witness")


def digest(cores):
    h = sha256()
    for v in cores:
        h.update(pack("<Q", v))
    return h.hexdigest()


def decisions(power, blocks, depths=DEPTHS):
    hits = [r for rows in blocks for r in rows if prime(r, power)]
    assert all(r.depth == DEPTHS[-1] for r in hits)
    cores = [r.core for r in hits]
    print(power, "survivors", *(sum(r.depth >= d for rows in blocks for r in rows) for d in depths))
    print(power, "positive", len(cores), digest(cores))
    return set(cores)


def followup():
    seen_p, seen_u = set(), set()
    training = population(*PANELS[0], seen_p, seen_u, set())
    hits = decisions(4, training)
    assert len(hits) == 2003
    tables = fit(training, hits)
    del training
    # Verify disjointness against old holdout axes without labeling those panels.
    for _, cutoff, _ in PANELS[1:]:
        for _ in axes(cutoff, seen_p, seen_u):
            pass

    frozen = {8: {}, 16: {}}
    panels = []
    for index, cutoff in enumerate(TAIL_CUTOFFS):
        power, bits = (8, 318) if index % 2 == 0 else (16, 635)
        # p is the largest prime in each core and is unique to its panel.
        rows = population(power, cutoff, bits, seen_p, seen_u, set(),
                          depths=TAIL_DEPTHS, seed=20261222050+index)
        for key, selected in freeze(rows, tables, tail=True).items():
            frozen[power].setdefault(key, array("Q")).extend(selected)
        panels.append((cutoff, power, rows))
    assert seen_p.isdisjoint(seen_u) and len(seen_p) == len(seen_u) == 11*1280

    positives = {8: set(), 16: set()}
    for cutoff, power, rows in panels:
        print("cutoff", cutoff)
        positives[power].update(decisions(power, rows, TAIL_DEPTHS))
    for power, picks in frozen.items():
        for (key, name), selected in picks.items():
            idle = len(picks[key, "uniform"])-len(selected)
            print(power, key, name, len(selected), len(positives[power].intersection(selected)),
                  idle, digest(selected))


def main():
    seen_p, seen_u, seen_cores = set(), set(), set()
    panels = {power: population(power, cutoff, bits, seen_p, seen_u, seen_cores)
              for power, cutoff, bits in PANELS}
    assert len(seen_cores) == 3*40*1024 and seen_p.isdisjoint(seen_u)
    training = decisions(4, panels[4])
    tables = fit(panels[4], training)
    frozen = {power: freeze(panels[power], tables) for power in (8, 16)}
    for power, picks in frozen.items():
        positives = decisions(power, panels[power])
        for (depth, name), selected in picks.items():
            print(power, depth, name, len(selected), len(positives.intersection(selected)),
                  digest(selected))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    parser = ArgumentParser()
    parser.add_argument("--tail", action="store_true", help="check only fresh panels after training")
    if parser.parse_args().tail:
        followup()
    else:
        main()
