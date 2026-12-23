"""Finite certificate of rational norm independence for adjacent GFN checkpoints."""

from collections import Counter
from itertools import product
from math import prod

from flint import fmpz
from gmpy2 import is_prime, jacobi, powmod

from gfn_trinomial import insert
from structure import primes_through


SEEDS = [r for r in primes_through(2017) if r != 3]
PERIOD = 36
FIRST = 23
WIDTH = len(SEEDS)


def progression():
    factors = fmpz((1 << PERIOD)-1).factor()
    powers = [[int(p)**j for j in range(e+1)] for p, e in factors]
    divisors = [prod(row) for row in product(*powers)]
    panel = sorted((h << t)+1 for h in divisors for t in range(1, FIRST+1)
                   if fmpz((h << t)+1).is_prime())
    assert len(panel) == len(set(panel)) == 2098 and WIDTH == 305
    print("Divisors positions primes retained-peak sum", len(divisors), FIRST*len(divisors),
          len(panel), panel[767], sum(panel[:768]))
    return panel[:768]


def bits(p):
    # Odd r contributes (1+r^(2^ell))/2. Multiplying by 2 instead
    # of dividing preserves the sign. The row for r=2 needs no twist.
    h = p-1
    while h % 2 == 0:
        h //= 2
    assert (p-1)//h <= 1 << FIRST and pow(2, PERIOD, h) == 1 % h
    powers = [pow(r, 1 << FIRST, p) for r in SEEDS]
    first = powers.copy()
    correction = jacobi(2, p)
    out = []
    for _ in range(PERIOD):
        row = 0
        for i, value in enumerate(powers):
            assert value != p-1
            sign = jacobi(1+value, p)
            if i:
                sign *= correction
            row = (row << 1) | (sign < 0)
            powers[i] = value*value % p
        out.append(row)
    assert powers == first
    return out


def comparison():
    assert pow(3, 48, 257) == 2
    words = Counter()
    primes = hits = literal = 0
    for step in range(1 << 21):
        p = 257+1536*step
        if not is_prime(p):
            continue
        primes += 1
        exponent = (p-1)//256
        z2 = int(powmod(2, exponent, p))
        if z2 != powmod(3, 48*exponent, p):
            continue
        assert fmpz(p).is_prime()
        hits += 1
        z3 = pow(3, exponent, p)
        assert pow(z3, 128, p) == p-1 and z2 == pow(z3, 48, p)
        assert pow(2, (p-1)//16, p) == 1
        assert pow(z3, 16, p) == pow(z2, -5, p)
        assert (z2 == 2) == (p == 257)
        literal += z2 == 2
        y = pow(3, (p-1)//64, p)
        assert pow(y, 32, p) == p-1
        signs = [jacobi(1-2*pow(y, a, p), p) for a in (1, -1, 3, 2, -2, 6)]
        assert 0 not in signs
        word = sum((sign < 0) << i for i, sign in enumerate(signs))
        words[word] += 1
        if hits == 768:
            break
    print("Comparison positions primes retained peak literal", step+1, primes, hits, p, literal)
    print("Words min max", len(words), min(words.values()), max(words.values()))
    assert hits == 768 and len(words) == 64


def main():
    panel = progression()
    rows = [bits(p) for p in panel]
    negatives = sum(row.bit_count() for vector in rows for row in vector)
    print("Signs negatives", len(panel)*WIDTH*PERIOD, negatives)
    prefixes = []
    for depth in range(PERIOD):
        pair_basis, alias_basis = {}, {}
        for i, vector in enumerate(rows, 1):
            first = vector[depth]
            second = vector[(depth+1) % PERIOD]
            insert((first << WIDTH) | first, alias_basis)
            insert((first << WIDTH) | second, pair_basis)
            if len(pair_basis) == 2*WIDTH:
                prefixes.append(i)
                break
        assert len(pair_basis) == 2*WIDTH and len(alias_basis) == WIDTH
    print("Depths joint-rank periodic-rank prefix-range", len(prefixes), 2*WIDTH,
          WIDTH, min(prefixes), max(prefixes))
    comparison()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable norm assertions")
    main()
