"""Degree-one arithmetic checks on the neighboring Mersenne addresses."""

import resource
from functools import reduce
from itertools import combinations
from math import prod
from operator import xor
from random import Random
from time import process_time

from flint import fmpz

from grid_inspector_mersenne_dyadic import depth, fold_bins
from grid_inspector_mersenne_neighbors import active_indices, direct, random_weights
from grid_inspector_mersenne_subset import square_row


def stream(p, h):
    """Collect all tested bits using the terminal run of each signed pair."""
    modulus = 2**p - 1
    word = 0
    for x in range(1, 2 ** (p - 1)):
        residue = x * x % modulus
        if residue:
            even = residue + (residue & 1)
            word ^= even ^ (even - 1)
    return word & (2**h - 2)


def degree_one_replay():
    rng = Random(2497)
    for p in range(9, 22, 2):
        modulus = 2**p - 1
        prime = bool(fmpz(modulus).is_prime())
        row = square_row(modulus)
        for h in sorted({depth(p), min(p - 1, 11)}):
            bins = fold_bins(row, p, h)
            indices = set(active_indices(bins, h))
            start = process_time()
            word = stream(p, h)
            spent = process_time() - start
            sign = word >> 1 & 1
            assert sign == (word >> 2 & 1)
            for k in range(3, h):
                assert ((word >> k & 1) ^ sign) == int(2 ** (k - 3) in indices)
            assert (word == 2**h - 2) == prime
            print(
                "p, h, word, target, ms", p, h, word, 2**h - 2, round(spent * 1000, 3)
            )
            if (p, h) in ((15, 11), (19, 5)):
                weights = random_weights(h - 3, rng)
                start = process_time()
                score = direct(p, weights, min(h - 3, (1 + p // 2).bit_length() - 1))
                print(
                    "Original field stream ms",
                    round(1000 * (process_time() - start), 3),
                )
                assert (score == 0) == prime


def valuation(x):
    assert x > 0
    return (x & -x).bit_length() - 1


def signed_depth(x):
    return valuation(x + 1 if x % 8 == 7 else x - 1)


def formal_triples():
    tests = 0
    for h in range(4, 11):
        k = 1 << h
        for a, b, c in combinations(range(7, k - 1, 8), 3):
            if a ^ b ^ c != k - 1:
                continue
            least = min(signed_depth(z) for z in (a, b, c))
            assert signed_depth(a * b * c) == least + 1 < h
            tests += 1
    print("Distinct triple checks", tests)


# Explicit auxiliary primes for products which match selected conditions.
# Their product differs from the actual Mersenne number in the middle bits.
CONTROLS = {
    521: (
        75557863725914323695143,
        151115727451828646866159,
        30862249550261434882047549804453906735670583,
        19480979971180044708505415378631310101923032996084195385666293215889,
    ),
    1279: (
        75557863725914325162247,
        151115727451828647293263,
        245813660067850174102183887989404396452708441841848314071045442311396690482287449104151345145862920119,
        3708250844652601296563059282632129732278928552975611333720800675351207098267420786251099323501424499755348181882526090121226056050223116235836581275362679254933613752111614255133297581689953510113923104342582937679104292517659779963053393,
    ),
}


def controls():
    for p, primes in CONTROLS.items():
        h = depth(p)
        width = 1 << h
        assert fmpz(p).is_prime()
        assert all(
            fmpz(q).is_prime() and q > 2**76 and q % (2 * p) == 1 for q in primes
        )
        assert [q % 32 for q in primes] == [7, 15, 23, 17]
        n = prod(primes)
        assert n.bit_length() == p and n < 2**p - 1
        top = p - ((2**p - 1) - n).bit_length()
        low = valuation(n + 1)
        assert low >= h + 1
        if p == 1279:
            assert all(n % m == (2**p - 1) % m for m in range(1, 129))
        proper = [
            signed_depth(prod(group))
            for size in range(1, 4)
            for group in combinations(primes, size)
        ]
        assert max(proper) < h
        assert reduce(xor, primes[:3]) % width == width - 1
        assert signed_depth(primes[-1]) == min(signed_depth(q) for q in primes[:3]) + 1
        # Independent small projection for the first quadratic coefficient.
        row = 0
        for d in primes[:3]:
            step = n // d
            for i in range(d % 64):
                row ^= 1 << (i * step % 32)
        assert active_indices(row, 5) == [3]
        print(
            "p, h, matching high and low bits, largest proper depth, A3",
            p,
            h,
            top,
            low,
            max(proper),
            1,
        )


def main():
    resource.setrlimit(resource.RLIMIT_CPU, (5, 6))
    started = process_time()
    controls()
    formal_triples()
    degree_one_replay()
    print("CPU seconds", process_time() - started)


if __name__ == "__main__":
    main()
