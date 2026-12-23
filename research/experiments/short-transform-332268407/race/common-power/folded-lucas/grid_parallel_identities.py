"""Reproduce archive-to-grid transfers and the random-translation selection bound."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from math import prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import numpy as np
from flint import arb, ctx, fmpz

from grid_flat_transfer import mertens

FILES = {
    "../aggregate-collision/factors.u32le": "843151a0420fff1d617e4bf414b281f4d242ab2eeda7c11502d85401fb1a74f5",
    "paired_band.u32le": "95a718ca8debc289c23b9e5b8c309d4d41a2fde912945477e53f654f8588238e",
    "proth_eta_band.u32le": "ac553a9e41e7a182ed3a64c3de38350acad470127c62a6681ab4828baf9ab25a",
    "proth_eta_band31.u32le": "96fcf9418ff6b61d89be68f4c4ee4952b04f109f0fcd45c2ef1f5594bf83cabc",
    "proth_eta_band34.u64le": "3685316170916c3da1a840f064317b53c8574e3e5dc2e54d02adbd21a8723f45",
    "grid_record_normhits.u32le": "1d9e3057a34b9b72a7df959bf988f7a6e733b13a8fedd3a21038c573eec3ddde",
}
PRIOR = "0a101e860496d4e33026acba2576076dbfbf2510da1f690c2a18e88e358a7f78"
AFTER = "a30ff888f29533e215cba71cb8aa48808b56ecfd1f2e63b21d3c9c6fec28d511"
SIDE = 1024
BOUND = 2_000_000


def native():
    for file, digest in FILES.items():
        assert sha256(Path(file).read_bytes()).hexdigest() == digest
    with TemporaryDirectory() as folder:
        exe, output = Path(folder)/"project", Path(folder)/"hits"
        run(["rtk", "proxy", "clang++", "-O3", "-Wall", "-Wextra", "-std=c++17",
             "grid_parallel_identities.cpp", "-o", exe], check=True)
        run(["rtk", "proxy", exe, *FILES, output], check=True)
        return np.loadtxt(output, dtype=np.int64)


def audit(hits, export):
    raw = Path("grid_parallel_traces.bits").read_bytes()
    assert sha256(raw).hexdigest() == PRIOR
    alive = np.unpackbits(np.frombuffer(raw, dtype=np.uint8), bitorder="little")
    assert alive.sum() == 134733
    assert hits.shape == (45191, 3)
    for stage, p, idx in hits.tolist():
        assert 0 <= idx < SIDE**2 and 0 <= stage <= 2 and BOUND < p < 1 << 34
        x, y = divmod(idx, SIDE)
        h = (1+6*x)*(402653185+6*y)
        assert fmpz(p).is_prime() and (pow(2, 332192810, p)*h+1) % p == 0
    selected = hits[alive[hits[:, 2]] == 1]
    assert len(selected) == 5911 and len(np.unique(selected[:, 1])) == 5847
    for stage, expected in enumerate((1050, 1083, 3600)):
        rows = hits[(hits[:, 0] == stage) & (alive[hits[:, 2]] == 1)]
        ids = np.unique(rows[:, 2])
        assert len(ids) == expected
        alive[ids] = 0
        print("Stage, hits, newly excluded, unresolved, example", stage, len(rows),
              len(ids), int(alive.sum()), rows[0].tolist())
    packed = np.packbits(alive, bitorder="little").tobytes()
    assert sha256(packed).hexdigest() == AFTER and alive.sum() == 129000
    print("Confirmed final mask", AFTER)
    dest = Path("grid_parallel_identities.bits")
    if export and not dest.exists():
        with dest.open("xb") as output:
            output.write(packed)
    if dest.exists():
        assert packed == dest.read_bytes()


def exact_crt():
    """Enumerate every first-hit transcript and independently recompute local laws."""
    primes = (7, 11, 13, 17)
    neighbors = (1, 7, 11, 13)
    period = prod(primes)
    counts = defaultdict(lambda: [0, 0])

    def label(i, t):
        return 1 + 256*(1+6*(t+i))

    def first(i, t):
        n = label(i, t)
        return next((p for p in primes if n % p == 0), 0)

    for t in range(period):
        answers = tuple(first(i, t) for i in neighbors)
        counts[answers][0] += 1
        counts[answers][1] += first(0, t) == 0
    unconditional = prod(Fraction(p-1, p) for p in primes)
    highest = Fraction(0)
    for answers, (draws, survived) in counts.items():
        allowed = joint = 1
        cap = Fraction(1)
        for p in primes:
            possible = set(range(p))
            for i, observed in zip(neighbors, answers):
                if observed and observed < p:
                    continue
                root = (-(1+256*(1+6*i))*pow(256*6, -1, p)) % p
                if observed == p:
                    possible.intersection_update({root})
                else:
                    possible.discard(root)
            allowed *= len(possible)
            joint *= sum(label(0, t) % p != 0 for t in possible)
            if p in answers or any(i % p == 0 for i in neighbors):
                cap *= Fraction(p, p-1)
        gain = Fraction(survived, draws)/unconditional
        assert (allowed, joint) == (draws, survived) and gain <= cap
        highest = max(highest, gain)
    print("CRT draws, transcripts, largest exact ratio", period, len(counts), highest)


def ceilings():
    ctx.prec = 128
    # At most one large collision prime per pair of distinct multipliers.
    largest = (1+6*1023)*(402653185+6*1023)
    assert largest < BOUND**2
    count = 2*(134733-1)
    prime = np.ones(8_000_001, dtype=bool)
    prime[:2] = False
    for p in range(2, 2829):
        if prime[p]:
            prime[p*p::p] = False
    small = np.flatnonzero(prime[:BOUND+1])
    extra = np.flatnonzero(prime[BOUND+1:])[:count]+BOUND+1
    assert len(small) == 148933 and len(extra) == count
    # log(p/(p-1)) <= 1/(p-1). Round each term upward to a dyadic rational.
    weight = 1 << 48
    upper = (arb(int(np.sum((weight+extra-2)//(extra-1))))/weight).exp()
    lower = arb(1)
    for p in small.tolist():
        lower *= arb(p)/(p-1)
    assert lower > arb("25.84")
    print("First-hit cap, charges, last prime", upper, count, int(extra[-1]))
    for d in (128, 4096, 1_000_000):
        y = d+7
        influence = mertens(y*arb(2).log(), 1)*arb(1/128).exp()/lower
        p = influence/8910156
        print("Aggregate charge exponent, ratio cap and 14-pick heuristic",
              d, float(influence), float(1-(1-p)**14))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Checks must be enabled")
    parser = ArgumentParser()
    parser.add_argument("--export", action="store_true")
    args = parser.parse_args()
    ctx.threads = 1
    exact_crt()
    ceilings()
    audit(native(), args.export)
