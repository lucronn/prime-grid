"""Randomly rounded readout of a pooled Proth power and one-pass controls."""
from fractions import Fraction
from hashlib import sha256
from math import gcd, log2, prod
from random import Random
from time import process_time

import numpy as np
from flint import ctx, fmpz

from proth_cm58wraptorus import ARCHIVE, FIRST, HIGH, M, MASK_HASH, N, SIZE


def budget():
    """Check the archived population and conservative bit bounds."""
    digest = sha256()
    count = 0
    assert ARCHIVE.stat().st_size == SIZE//8
    with ARCHIVE.open("rb") as data:
        while chunk := data.read(1 << 17):
            live = np.unpackbits(np.frombuffer(chunk, np.uint8), bitorder="little")
            digest.update(live)
            count += int(live.sum())
    assert digest.hexdigest() == MASK_HASH and count == N
    assert HIGH > 2*(FIRST+6*(SIZE-1)) > 1 << 29
    assert 29*(FIRST+6*(SIZE-1))**2 < 1 << 63
    assert N*(M+63)+1 < 1 << 52 and N < 1 << 24

    s = (M-1)//2-52
    assert 52+2*s-(M-2) == -51
    assert (M+63) < 1 << 51
    eta = Fraction(1, 4096)
    assert 6/eta < 1 << 15
    for error in (Fraction(1, 3), Fraction(1, 100), Fraction(1, 2**40)):
        lost = (2*error+Fraction(1, 2**100))/(1-eta)
        state = N*((s-15)*(1-lost)-1)-1
        print("Worst error, lower bytes rounded down", error, int(state/8))

    assert Fraction((M+63)//29, 2**29)+Fraction(1, 2**117) < Fraction(1, 32)
    assert N*(Fraction(1, 2**65)+Fraction(1, 2**80)+Fraction(1, 2**180)) < Fraction(1, 2**40)
    for name, length_bits in (("expanded", M+51), ("reduced", 52)):
        u = length_bits//2
        assert 2*u == length_bits
        width = u+71
        assert width-(u+3)-2 == 66
        counters = N*width
        total = counters+32*(M+180)+SIZE
        print(name, "width, counter bytes, bytes with masks/scratch/list",
              width, (counters+7)//8, (total+7)//8)


def diameter():
    """Exhaust all symmetric step sets including zero on the small odd cycles."""
    checks = 0
    for n in range(3, 22, 2):
        for mask in range(1 << (n//2)):
            steps = {0}
            for k in range(1, n//2+1):
                if mask & (1 << (k-1)):
                    steps.update((k, n-k))
            distance = 0
            reached = {0}
            while True:
                extended = {(a+b) % n for a in reached for b in steps}
                if extended == reached:
                    break
                reached = extended
                distance += 1
            assert distance*len(steps) < 3*len(reached)
            for p in (3, 5, 7, 11, 13, 17, 19):
                if n % p == 0:
                    assert (n//p in reached) == (len(reached) % p == 0)
            checks += 1
    print("Step-set diameter checks", checks)


def entropy(p):
    return -sum(x*log2(x) for x in p if x)


def channel_check(rng):
    """Compute entropy loss, KL and TV directly on small finite state channels."""
    checks = 0
    for n in (5, 9, 15):
        for width in (2, 4, 7):
            joint = np.zeros((width, n))
            joint[0, 0] = 1
            for _ in range(5):
                before = after = kl = tv2 = 0.0
                updated = np.zeros_like(joint)
                transitions = []
                for row in joint:
                    mass = row.sum()
                    if mass == 0:
                        continue
                    before += mass*entropy(row/mass)
                    for u in range(n):
                        dest = rng.randrange(width)
                        shifted = np.roll(row, u)
                        updated[dest] += shifted/n
                        transitions.append((dest, mass/n, shifted/mass))
                for row in updated:
                    if row.sum():
                        after += row.sum()*entropy(row/row.sum())
                for dest, prob, p in transitions:
                    q = updated[dest]/updated[dest].sum()
                    tv2 += prob*(abs(p-q).sum()/2)**2
                    kl += prob*sum(a*log2(a/b) for a, b in zip(p, q, strict=True) if a)
                assert abs(after-before-kl) < 1e-11 and tv2 <= kl+1e-11
                joint = updated
                checks += 1
    print("Conditional entropy identities", checks)


def pool(m, starts):
    """Construct the CRT seed on a reduced quadratic grid."""
    moduli, modulus, seed = [], 1, 0
    for s in starts:
        k = 29*s*s
        assert k < 1 << m
        n = 1+(k << m)
        assert gcd(n, modulus) == 1
        seed += modulus*((pow(3, k, n)-seed)*pow(modulus, -1, n) % n)
        modulus *= n
        moduli.append(n)
    seed += modulus
    reduced = (pow(seed, 1 << (m-1), modulus)+1) % modulus
    primes = [bool(fmpz(n).is_prime()) for n in moduli]
    assert [reduced % n == 0 for n in moduli] == primes
    assert all(gcd(reduced, n) == (n if hit else 1)
               for n, hit in zip(moduli, primes, strict=True))
    return moduli, seed, reduced


def read(value, moduli, rng, extra):
    """Read bytes least significant first. The toy chooses exact uniform units."""
    size = max(1, (value.bit_length()+7)//8)
    u = ((size-1).bit_length()+1)//2
    threshold = 1 << (u+3)
    width = u+extra
    mask = (1 << width)-1
    multipliers = []
    for n in moduli:
        a = rng.randrange(n)
        while gcd(a, n) != 1:
            a = rng.randrange(n)
        multipliers.append(a)
    counts = [0]*len(moduli)
    for j, digit in enumerate(value.to_bytes(size, "little")):
        if not digit:
            continue
        for i, n in enumerate(moduli):
            residue = multipliers[i]*digit*pow(256, j, n) % n
            whole, fraction = divmod(residue << width, n)
            counts[i] = (counts[i]+whole+int(rng.randrange(n) < fraction)) & mask
    return [min(x, -x & mask) <= threshold for x in counts]


def samples(rng):
    moduli, seed, reduced = pool(13, (1, 7, 13))
    expanded = seed**4096+1
    assert expanded % prod(moduli) == reduced
    for value in (expanded, reduced):
        truth = [value % n == 0 for n in moduli]
        assert read(value, moduli, rng, 20) == truth
        print("Small full/reduced bits, hits", value.bit_length(), truth)

    starts = (3073, 3079, 3085, 3097, 3103, 3109, 3121, 3127,
              3133, 3139, 3151, 3157, 3163, 3169, 3175, 3187)
    moduli, _, reduced = pool(31, starts)
    modulus = prod(moduli)
    values = [reduced, 0, modulus, modulus-1]
    for _ in range(96):
        planted = prod(rng.sample(moduli, rng.randrange(4)))
        values.append(planted*rng.randrange(1, modulus//planted))
    start = process_time()
    reference = [[x % n == 0 for n in moduli] for x in values]
    direct = process_time()-start
    assert sum(reference[0]) == 3
    for extra in (7, 20):
        start = process_time()
        marked = [read(x, moduli, rng, extra) for x in values]
        elapsed = process_time()-start
        scores = [(hit, got) for expected, observed in zip(reference, marked, strict=True)
                  for hit, got in zip(expected, observed, strict=True)]
        missed = sum(hit and not got for hit, got in scores)
        extra_hits = sum(got and not hit for hit, got in scores)
        print("Extra bits, decisions, hits, missed, extra flags, seconds direct/sketch",
              extra, len(scores), sum(sum(row) for row in reference),
              missed, extra_hits, direct, elapsed)
        assert not missed
        if extra == 20:
            assert not extra_hits


if __name__ == "__main__":
    ctx.threads = 1
    rng = Random(2026121891)
    start = process_time()
    budget()
    diameter()
    channel_check(rng)
    samples(rng)
    print("CPU seconds", round(process_time()-start, 4))
