"""Noncyclic power histograms and short counts on the saved survivor list."""

from fractions import Fraction
from hashlib import sha256
from math import gcd, prod
from random import Random
from time import process_time

import numpy as np
from flint import fmpz

from proth_divisor_band import LIMIT, MASK, MASK_DIGEST, RATE, probability_bounds
from proth_divisor_channels import multiplier, ordered_block
from proth_divisor_order import M, Q, WIDTH, decode, family, full_count


SIZE = 3_050_000
T = Q**3
FILTERS = (0b00101010, 0b11000100)


def reduced_power(x, p, modulus):
    """Power the numerator in lowest terms, retaining the denominator."""
    h = gcd(x, modulus)
    return h*pow(x//h, p, modulus//h)


def local_power(x, p, modulus):
    """Independent repair, preserving all local nonunits instead."""
    high = 1 << modulus.bit_length().bit_length()
    d = gcd(pow(x, high, modulus), modulus)
    other = modulus//d
    projector = d*pow(d, -1, other)
    return (x + projector*(pow(x, p, modulus)-x)) % modulus


def recover(bucket, p, t, residue, base=1):
    """Recover D mod t from P mod t, P mod p and a supplied count mod p."""
    c = (base+t*(1-bucket)) % p
    if not 0 < c < t or gcd(c, t) != 1:
        raise ValueError("inconsistent complementary residue")
    return residue*pow(c, -1, t) % t


def small_checks():
    examples = [(11, 23*9), (31, 125*311), (5, 11**2*7), (3, 13*85*205)]
    examples += [(p, n) for p in (3, 5, 7, 11, 13) for n in range(2, 301) if n % p]
    totals = [0]*6
    for p, n in examples:
        split = [int(r)**a for r, a in fmpz(n).factor() if (r-1) % p == 0]
        d = prod(split)
        radical = prod(int(r) for r, _ in fmpz(d).factor())
        counts = [0]*n
        local = [0]*n
        raw = [0]*n
        for x in range(n):
            counts[reduced_power(x, p, n)] += 1
            local[local_power(x, p, n)] += 1
            raw[pow(x, p, n)] += 1
        assert all(c % p == (y % d == 0) for y, c in enumerate(counts))
        assert all(c % p == (y % radical == 0) for y, c in enumerate(local))
        totals[0] += 1
        totals[1] += n
        totals[2] += d != radical
        totals[3] += any(c % p != (y % d == 0) for y, c in enumerate(raw))
        for t in range(2, p+1):
            if gcd(t, n) > 1:
                continue
            for stride, histogram in ((d, counts), (radical, local)):
                z = sum(histogram[::t]) % p
                assert z == sum(histogram[:(n+t-1)//t]) % p
                assert recover(z, p, t, n % t, n % p) == stride % t
            totals[4] += 1
        first = sum(counts[::p]) % p
        assert first == ((n//d+p-1)//p) % p
        if n % p == 1:
            assert ((n-1)//p+1-first) % p == ((d-1)//p) % p
            totals[5] += 1
    print("Examples, inputs, repeated split, raw mismatches, bucket pairs, extra digits:", *totals)
    assert all(totals)


def project(labels):
    """Compute P mod q^3 by keeping the linear and quadratic terms."""
    size = len(labels)
    total = int(labels.sum(dtype=np.uint64))
    squares = 0
    for start in range(0, size, 2048):
        chunk = labels[start:start+2048].astype(np.uint64)
        squares += int(chunk @ chunk)
    scale = pow(2, M, T)
    tag = 1+scale
    ratio = scale*pow(tag, -1, T) % T
    second = ratio*((squares-total)//2) + ratio**2*((total**2-squares)//2)
    result = pow(tag, size, T)*(1+Q*ratio*total+Q**2*second) % T
    return result


def projected_checks(labels, bit, factors):
    p = factors[bit]
    entire = project(labels)
    assert int(labels[-1]) < 1 << WIDTH and np.all(labels & (1 << bit))
    assert (int(labels[-1]), entire) == (
        (47_083_531, 1869649367183155210255461),
        (47_098_503, 961487043245519720061606),
    )[bit]
    assert full_count(entire % Q) == len(labels)
    rng = Random(p)
    scale = pow(2, M, T)

    def candidate(label):
        return (1+scale*multiplier(label, factors)) % T

    sample = [int(labels[rng.randrange(SIZE)]) for _ in range(512)]
    assert project(np.array(sample, dtype=np.uint32)) == prod(map(candidate, sample)) % T
    cases = [[], [0], [SIZE-1], [0, SIZE-1]]
    cases.extend(rng.sample(range(SIZE), k) for k in range(1, 9) for _ in range(32))
    for indices in cases:
        planted = sorted(int(labels[i]) for i in indices)
        product = prod(map(candidate, planted)) % T
        complement = entire*pow(product, -1, T) % T
        # Lift the supplied complement to 1 mod p before counting its interval.
        lift = complement+T*((1-complement)*pow(T, -1, p) % p)
        bucket = ((lift+T-1)//T) % p
        answer = recover(bucket, p, T, entire)
        assert answer == product and full_count(answer % Q) == len(planted)
        if len(planted) <= 2:
            assert decode(answer, M, Q, 1+Q, WIDTH) == planted
    print("Block, last label, product mod q^3, planted cases:", bit, int(labels[-1]), entire, len(cases))


def planning():
    lower = probability_bounds(2*SIZE, RATE)[0][0]
    any_hit, one_two = probability_bounds(SIZE, RATE)
    overflow = 2*(any_hit[1]-one_two[0])
    root_bits = (M+3225+1)//2
    rough = 1+Fraction(root_bits//22, LIMIT)
    risk = 2*SIZE*rough*(1+root_bits*Fraction(694, 1000))/(1 << 125)
    success = lower-overflow-risk
    assert success > Fraction(50111, 100000)
    print("Any hit lower, overflow upper, risk upper, success lower:",
          *map(float, (lower, overflow, risk, success)))
    print("Seconds per label, minimum dense TB per product:", 27_022_998/(2*SIZE), SIZE*M/8e12)


def main():
    if not __debug__:
        raise RuntimeError("enable verification assertions")
    start = process_time()
    small_checks()
    mask = MASK.read_bytes()
    assert sha256(mask).hexdigest() == MASK_DIGEST
    factors = family()
    for bit, pattern in enumerate(FILTERS):
        projected_checks(ordered_block(mask, pattern, SIZE), bit, factors)
    planning()
    print("CPU seconds:", round(process_time()-start, 3))


if __name__ == "__main__":
    main()
