"""Exact reverse additive noise on CRT coordinates of the quadratic label index."""

from bisect import bisect_right
from collections import Counter
from hashlib import sha256
from itertools import accumulate, product
from math import gcd, prod
from mmap import ACCESS_READ, mmap
from random import Random
from statistics import median
from time import process_time

from flint import ctx, fmpz

from proth_cm58wraptorus import ARCHIVE, FIRST, M, N, SIZE


PRIMES = (31, 37, 47, 83)
SHIFTS = (1, 2, 4)
PATHS = 1 << len(SHIFTS)
SEED = 2_026_121_817


def volume(primes, size=SIZE):
    width = prod(primes)
    blocks = (size + width - 1) // width
    return blocks * prod(p - 2 for p in primes)


def optimize():
    # Search every four-prime rectangle whose clean size can match the incumbent.
    target = volume(PRIMES)
    cutoff = 2 + target // (29 * 35 * 45)
    split = [p for p in range(5, cutoff + 1)
             if fmpz(p).is_prime() and fmpz(-58).jacobi(p) == 1]
    assert split[:5] == [31, 37, 47, 59, 61]
    assert prod(split[:3]) * target < SIZE * prod(p - 2 for p in split[:3])
    assert prod(p - 2 for p in split[:5]) > target
    cases = []

    def visit(start, chosen, mass):
        if len(chosen) == 4:
            cases.append((volume(chosen), chosen))
            return
        for j in range(start, len(split)):
            p = split[j]
            if mass * (p - 2)**(4 - len(chosen)) > target:
                break
            visit(j + 1, chosen + (p,), mass * (p - 2))

    visit(0, (), 1)
    assert [row for row in cases if row[0] <= target] == [(target, PRIMES)]
    print("Optimum, last possible prime, four-prime cases", min(cases), cutoff, len(cases))


class Cycle:
    def __init__(self, p, width):
        self.p = p
        self.lift = width // p * pow(width // p, -1, p)
        coefficient = 29 * pow(2, M, p)
        self.good = [r for r in range(p) if (1 + coefficient * (FIRST + 6 * r)**2) % p]
        self.bad = sorted(set(range(p)) - set(self.good))
        assert len(self.bad) == 2
        counts = [int(r in self.good) for r in range(p)]
        self.steps = []
        for shift in SHIFTS:
            self.steps.append((shift, counts))
            counts = [counts[r] + counts[(r - shift) % p] for r in range(p)]
        self.steps.reverse()
        self.cumulative = list(accumulate(counts, initial=0))
        assert self.cumulative[-1] == PATHS * (p - 2)

    def reverse(self, rank):
        # The residual rank chooses a path uniformly within each posterior branch.
        r = bisect_right(self.cumulative, rank) - 1
        rank -= self.cumulative[r]
        for shift, counts in self.steps:
            if rank >= counts[r]:
                rank -= counts[r]
                r = (r - shift) % self.p
        return r


class Rectangle:
    def __init__(self, primes, size):
        self.width = prod(primes)
        self.cycles = [Cycle(p, self.width) for p in primes]
        self.volume = volume(primes, size)
        self.paths = self.volume * PATHS**len(primes)

    def reverse(self, rank):
        x = 0
        for cycle in self.cycles:
            rank, part = divmod(rank, cycle.cumulative[-1])
            x += cycle.reverse(part) * cycle.lift
        return x % self.width + rank * self.width

    def wheel(self, rank):
        x = 0
        for cycle in self.cycles:
            rank, part = divmod(rank, len(cycle.good))
            x += cycle.good[part] * cycle.lift
        return x % self.width + rank * self.width

    def count(self, size):
        # Inclusion-exclusion with either forbidden residue or no restriction.
        total = 0
        for choices in product(*[[None, *c.bad] for c in self.cycles]):
            modulus, x, sign = 1, 0, 1
            for c, r in zip(self.cycles, choices, strict=True):
                if r is not None:
                    x += c.lift * r
                    modulus *= c.p
                    sign = -sign
            total += sign * ((size + modulus - 1 - x % modulus) // modulus)
        return total


def exact_checks(rectangle):
    for c in rectangle.cycles:
        counts = Counter(c.reverse(j) for j in range(c.cumulative[-1]))
        assert counts == Counter({x: PATHS for x in c.good})
        print("Prime, forbidden coordinates, reverse paths", c.p, c.bad, c.cumulative[-1])
    size = 2305
    small = Rectangle(PRIMES[:2], size)
    goal = {i for i in range(size) if all((1 + 29 * (FIRST + 6 * i)**2 * pow(2, M, p)) % p
                                          for p in PRIMES[:2])}
    wheels = [i for i in map(small.wheel, range(small.volume)) if i < size]
    reverse = Counter(i for i in map(small.reverse, range(small.paths)) if i < size)
    assert sorted(wheels) == sorted(goal) and small.count(size) == len(goal)
    assert reverse == Counter({i: PATHS**2 for i in goal})
    print("Tiny size, eligible, paths", size, len(goal), small.paths)


def benchmark(rectangle, name, accepts, draws):
    # Reuse replicate seeds across methods. Draw with replacement and no ranking.
    methods = [("raw", SIZE, int)]
    if name == "fresh":
        methods.append(("staged", SIZE, int))
    methods += [("wheel", rectangle.volume, rectangle.wheel),
                ("reverse", rectangle.paths, rectangle.reverse)]
    small = 29 * pow(2, M, rectangle.width) % rectangle.width
    for method, bound, generate in methods:
        staged = method == "staged"
        costs = []
        proposals = checks = 0
        digest = sha256()
        for rep in range(3):
            rng = Random(SEED + rep)
            hits = []
            start = process_time()
            while len(hits) < draws:
                i = generate(rng.randrange(bound))
                proposals += 1
                if staged and gcd(1 + small * (FIRST + 6 * i)**2, rectangle.width) > 1:
                    continue
                if i < SIZE:
                    checks += 1
                    if accepts(i):
                        hits.append(i)
            costs.append(process_time() - start)
            for i in hits:
                assert all(i % c.p in c.good for c in rectangle.cycles)
                digest.update(i.to_bytes(4, "little"))
        if method == "raw":
            raw_digest = digest.digest()
        if staged:
            assert raw_digest == digest.digest()
        print(name, method, "draws, proposals, checks, median ms per batch, SHA-256",
              3 * draws, proposals, checks, round(median(costs) * 1000, 4), digest.hexdigest())


def main():
    ctx.threads = 1
    start = process_time()
    optimize()
    rectangle = Rectangle(PRIMES, SIZE)
    exact_checks(rectangle)
    print("Width, padded clean, in-range clean, raw and padded proposals per archived hit",
          rectangle.width, rectangle.volume, rectangle.count(SIZE), SIZE / N, rectangle.volume / N)
    print("Proposal gain and membership gain", SIZE / rectangle.volume, SIZE / rectangle.count(SIZE))

    # Build a smaller membership oracle without enumerating any label interval.
    begin = process_time()
    primorial = fmpz.primorial_ui(4096)
    coefficient = 29 * pow(fmpz(2), M, primorial) % primorial
    print("Primorial setup ms", (process_time() - begin) * 1000)
    benchmark(rectangle, "fresh", lambda i: primorial.gcd(1 + coefficient * (FIRST + 6 * i)**2) == 1,
              512)

    with ARCHIVE.open("rb") as source, mmap(source.fileno(), 0, access=ACCESS_READ) as packed:
        assert len(packed) == SIZE // 8
        benchmark(rectangle, "snapshot", lambda i: (packed[i >> 3] >> (i & 7)) & 1, 2048)
    print("CPU", process_time() - start)


if __name__ == "__main__":
    main()
