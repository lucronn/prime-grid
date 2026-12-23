"""Test a short 3-adic prime-location readout and collide short input residues."""
from math import prod

import numpy as np
from flint import fmpz

from principal_window import FINAL_CUTOFF, FIRST, endpoints, prime_table, progression


DIGITS = 18
MODULUS = 3**(DIGITS+1)


def label(j):
    return (1 + 5*pow(2, FIRST+2*j, MODULUS)) % MODULUS


def singleton(g, a):
    """Assumes exactly one hit. Decode the index by a discrete logarithm to base four."""
    target = (g-1)*pow(5*pow(2, a, MODULUS), -1, MODULUS) % MODULUS
    assert target % 3 == 1
    j = 0
    step = 1
    for _ in range(DIGITS):
        ratio = (target*pow(4, -j, 9*step)) % (9*step)
        assert (ratio-1) % (3*step) == 0
        j += step*((ratio-1)//(3*step))
        step *= 3
    assert pow(4, j, MODULUS) == target
    return j


def counterexample():
    sets = [[77, 85, 93, 111, 131, 145, 149], [77, 79, 97, 101, 137, 139, 149]]
    for exponents in sets:
        p = prod(1+(5 << m) for m in exponents)
        assert p % MODULUS == 823_907_384
        g, _ = endpoints(77, exponents)
        primes = [m for m in exponents if fmpz(1+(5 << m)).is_prime()]
        assert g == prod(1+(5 << m) for m in primes)
        if primes:
            assert len(primes) == 1 and 77+2*singleton(g % MODULUS, 77) == primes[0]
        print("P, G residues, prime exponents", p % MODULUS, g % MODULUS, primes)


def control_pairs():
    """Select 36 disjoint pairs of composites that passed the 18-bit sieve."""
    steps = [(q, hit) for q in prime_table(1 << 20)
             if (hit := progression(FIRST, q)) is not None]

    def factors(offset):
        table = np.zeros(150_000, dtype=np.int32)
        for q, (first, period) in reversed(steps):
            table[(first-offset) % period::period] = q
        return table

    base = factors(0)
    claimed = {}
    pairs = []
    for d in range(DIGITS):
        gap = 3**d
        shifted = factors(gap)
        matches = np.flatnonzero((base > FINAL_CUTOFF) & (shifted > FINAL_CUTOFF))
        chosen = []
        for index in matches:
            j = int(index)
            if j in claimed or j+gap in claimed:
                continue
            chosen.append((j, j+gap))
            claimed[j] = int(base[j])
            claimed[j+gap] = int(shifted[j])
            if len(chosen) == 2:
                break
        assert len(chosen) == 2
        pairs.append(chosen)

    # Independent verification uses direct modular powers, without the sieve logs.
    check_primes = prime_table(FINAL_CUTOFF)
    for j, q in claimed.items():
        m = FIRST + 2*j
        assert 0 <= j < FIRST and FINAL_CUTOFF < q < (1 << 20)
        assert fmpz(q).is_prime() and (5*pow(2, m, q)+1) % q == 0
        assert all((5*pow(2, m, p)+1) % p for p in check_primes)
    print("verified composites, factor range", len(claimed), min(claimed.values()),
          max(claimed.values()))
    return pairs


def mimic(target, pairs):
    """Use one element per pair to match any 1 mod 3 target modulo 3^19."""
    chosen = [left for options in pairs for left, _ in options]
    current = prod(map(label, chosen)) % MODULUS
    for d, options in enumerate(pairs):
        modulus = 3**(d+2)
        ratio = target*pow(current, -1, modulus) % modulus
        assert (ratio-1) % (modulus//3) == 0
        flips = (2*((ratio-1)//(modulus//3))) % 3
        for i, (left, right) in enumerate(options):
            unit = label(right)*pow(label(left), -1, MODULUS) % MODULUS
            assert unit % modulus == 1 + 2*(modulus//3)
            if i < flips:
                chosen[2*d+i] = right
                current = current*unit % MODULUS
        assert current % modulus == target % modulus
    assert prod(map(label, chosen)) % MODULUS == target
    return chosen


if __name__ == "__main__":
    counterexample()
    positions = [0, 1, 2, FIRST//3, FIRST//2, FIRST-2, FIRST-1]
    assert all(singleton(label(j), FIRST) == j for j in positions)
    print("synthetic singletons decoded", positions)
    pairs = control_pairs()
    probes = [1, 4, MODULUS-2] + [1+3*(pow(17, j, MODULUS//3)) for j in range(1024)]
    for target in probes:
        mimic(target, pairs)
    print("successful projection controls", len(probes))
