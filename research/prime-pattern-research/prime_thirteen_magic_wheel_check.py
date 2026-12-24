"""Independent integer replay of the miniature affine line and its five selections."""

from argparse import ArgumentParser
from functools import cache
from hashlib import sha256
from math import gcd, isqrt, lcm, prod

import numpy as np


PANELS = {
    55: (10_000_019, 4, 1),
    58: (999_983, 5, 262_145),
    77: (10_000_019, 7, 524_289),
}
WIDTH, BLOCKS, QUOTA = 1024, 128, 256
STEP = 30_030
SEEDS = tuple(14_933_623 + j*STEP for j in range(13))
WHEEL = lcm(STEP, 10**8)
PRIMES = tuple(p for p in range(17, 98) if all(p % d for d in range(2, isqrt(p)+1)))
PRODUCT = prod(PRIMES)


def digest(shifts):
    return sha256(np.asarray(sorted(shifts), dtype="<u8").tobytes()).hexdigest()


@cache
def least_bit(common):
    """Decode the first divisor from a scalar gcd with the squarefree product."""
    if common == 1:
        return 0
    return next(1 << i for i, p in enumerate(PRIMES) if common % p == 0)


@cache
def score(mask):
    # At a miss, the number still live is 12 minus the previous set bits.
    factors = [p-12+(mask & ((1 << i)-1)).bit_count()
               for i, p in enumerate(PRIMES) if not mask & (1 << i)]
    return 10**9 * prod(d-1 for d in factors) // prod(factors)


def select(digits):
    base, exponent, start = PANELS[digits]
    assert all(base % d for d in range(2, isqrt(base)+1))
    power = base**exponent
    stride = power*WHEEL
    inverse = pow(power, -1, WHEEL)
    step = (10**(digits-8)//stride+1)*stride + power*inverse
    assert gcd(step*stride, PRODUCT) == 1
    intercepts = [1 + n*step - power*inverse for n in SEEDS]
    stop = start + WIDTH*BLOCKS
    for seed, intercept in zip(SEEDS, intercepts, strict=True):
        assert gcd(seed, WHEEL) == 1
        for k in (start, stop-1):
            value = intercept + k*stride
            assert value // 10**(digits-8) == seed and value % 10**8 == seed
            assert value % WHEEL == seed and value < power**2
    center = intercepts.pop(7)
    rng = np.random.Generator(np.random.PCG64(20261224500+digits))
    chosen = {name: [] for name in ("uniform", "rank", "shuffled", "direct", "combined")}
    surviving = []
    masks = []
    all_scores = []
    for left in range(start, stop, WIDTH):
        scores, eligible = [], []
        for i in range(WIDTH):
            offset = (left+i)*stride
            mask = 0
            for intercept in intercepts:
                bit = least_bit(gcd(intercept+offset, PRODUCT))
                assert not mask & bit
                mask |= bit
            masks.append(mask)
            scores.append(score(mask))
            if gcd(center+offset, PRODUCT) == 1:
                eligible.append(i)
                surviving.append(left+i)
        all_scores.extend(scores)
        assert len(eligible) >= QUOTA
        priority = rng.permutation(WIDTH).tolist()
        shuffled = [scores[i] for i in rng.permutation(WIDTH)]
        uniform = sorted(range(WIDTH), key=priority.__getitem__)
        direct = sorted(eligible, key=priority.__getitem__)
        # Stable descending sorts retain the shared priority within each tie.
        orders = {
            "uniform": uniform,
            "rank": sorted(uniform, key=scores.__getitem__, reverse=True),
            "shuffled": sorted(uniform, key=shuffled.__getitem__, reverse=True),
            "direct": direct,
            "combined": sorted(direct, key=scores.__getitem__, reverse=True),
        }
        for name, order in orders.items():
            chosen[name].extend(left+i for i in order[:QUOTA])
    print(digits, "masks", sha256(np.asarray(masks, dtype="<u4").tobytes()).hexdigest())
    print(digits, "scores", sha256(np.asarray(all_scores, dtype="<u4").tobytes()).hexdigest())
    print(digits, "direct survivors", len(surviving), digest(surviving))
    for name, shifts in chosen.items():
        assert len(set(shifts)) == QUOTA*BLOCKS
        print(digits, name, digest(shifts), flush=True)
    return center, stride, surviving, chosen


def proved(value, base):
    """Use Python integers, a full Fermat check and one known prime power."""
    for witness in (3, 5, 7, 11, 13, 2):
        if pow(witness, value-1, value) != 1:
            return False
        common = gcd(pow(witness, (value-1)//base, value)-1, value)
        if common != value:
            # A nontrivial proper gcd is a divisor. Otherwise the entire
            # base power in value-1 divides the order modulo each prime factor.
            return common == 1
    raise ArithmeticError("No definitive witness for this center")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("digits", nargs="+", type=int, choices=tuple(PANELS))
    args = parser.parse_args()
    frozen = {d: select(d) for d in args.digits}
    for digits, (center, stride, surviving, chosen) in frozen.items():
        base = PANELS[digits][0]
        primes = {k for k in surviving if proved(center+k*stride, base)}
        print(digits, "proved", len(primes), digest(primes))
        for name, shifts in chosen.items():
            print(digits, name, "hits", len(primes.intersection(shifts)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the checks")
    main()
