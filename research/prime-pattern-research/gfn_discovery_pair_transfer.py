"""Paired versus separate right sides on identical small multiplication rings."""

from collections import defaultdict
from random import Random
from time import process_time_ns

import gmpy2 as mp

from gfn_discovery_pair_check import FIRST, INSIDE, MIXED, SHIFT, Witness, scan
from gfn_joint_rows import joint


def sample(seed, modulus, rng):
    acc = mp.mpz(rng.randrange(int(modulus)))
    correction = rng.getrandbits(FIRST)
    for _ in range(INSIDE):
        correction = 2*correction+rng.getrandbits(MIXED)
    end = mp.powmod(seed, 1 << SHIFT, modulus)
    end = end*mp.powmod(acc, (1 << MIXED)-2, modulus) % modulus
    end = end*mp.powmod(3, correction, modulus) % modulus
    return Witness(seed, end, acc, correction)


def separate(left, right, modulus):
    for span in (left, right):
        answer = joint(span.acc, span.seed, 1, SHIFT, MIXED, span.correction, modulus, True)
        assert answer == span.end


def together(left, right, modulus):
    assert scan(left, right, modulus)[0] == right.end


def benchmark(exponent, rng):
    modulus = mp.mpz(12)**exponent+1
    totals = defaultdict(int)
    print("Ring exponent, bits", exponent, modulus.bit_length())
    print("Case, first, separate CPU ms, paired CPU ms")
    for i in range(-2, 8):
        left = sample(mp.mpz(rng.randrange(int(modulus))), modulus, rng)
        right = sample(left.end, modulus, rng)
        functions = (together, separate) if i % 2 else (separate, together)
        elapsed = {}
        for check in functions:
            start = process_time_ns()
            check(left, right, modulus)
            elapsed[check] = process_time_ns()-start
            if i >= 0:
                totals[i % 2, check] += elapsed[check]
        if i >= 0:
            print(i+1, functions[0].__name__, *(round(elapsed[f]/1e6, 4) for f in (separate, together)))
    for order in (0, 1):
        old, new = totals[order, separate], totals[order, together]
        print("Order, CPU ms, ratio", order, round(old/1e6, 4), round(new/1e6, 4), round(old/new, 6))
        assert 0 < new < old
    old = totals[0, separate]+totals[1, separate]
    new = totals[0, together]+totals[1, together]
    print("Total CPU ms, ratio", round(old/1e6, 4), round(new/1e6, 4), round(old/new, 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    generator = Random(20261222971)
    for k in (2048, 4096):
        benchmark(k, generator)
