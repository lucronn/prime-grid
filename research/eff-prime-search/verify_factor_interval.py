"""Trial-factor an inclusive interval of k for divisors q = 2kp + 1 of M_p."""

import argparse
from itertools import compress
from math import isqrt
from time import monotonic

import gmpy2


def primes_to(limit):
    sieve = bytearray(b'\x01') * (limit + 1)
    for s in range(2, isqrt(limit) + 1):
        if sieve[s]:
            sieve[s*s::s] = bytes((limit - s*s) // s + 1)
    return [s for s in range(3, limit + 1, 2) if sieve[s]]


def factor_interval(p, first, last, sieve_limit=16384, block_size=1 << 20):
    if p < 3 or p % 2 == 0 or first < 1 or last < first:
        raise ValueError('expected an odd prime exponent and a positive inclusive interval')
    if any(p % t == 0 for t in range(3, isqrt(p) + 1, 2)):
        raise ValueError('composite exponent')
    stride = 2*p
    if stride*first + 1 <= sieve_limit:
        raise ValueError('small sieve primes must be below the interval of possible factors')
    forbidden = [(s, -pow(stride, -1, s) % s) for s in primes_to(sieve_limit) if stride % s]
    factors = []
    tested = 0
    for start in range(first, last + 1, block_size):
        size = min(block_size, last - start + 1)
        pattern = bytes((stride*k + 1) % 8 in (1, 7) for k in range(start, start + 4))
        keep = bytearray((pattern * ((size + 3) // 4))[:size])
        for s, residue in forbidden:
            offset = (residue - start) % s
            if offset < size:
                keep[offset::s] = bytes((size - 1 - offset) // s + 1)
        tested += keep.count(1)
        for k in compress(range(start, start + size), keep):
            q = stride*k + 1
            if gmpy2.powmod(2, p, q) == 1:
                assert pow(2, p, q) == 1
                factors.append(q)
    return tested, factors


def known_answers():
    # The 76-bit factor of M83 and the 89-bit Mersenne prime bracket the target band.
    for p, q in ((83, 57912614113275649087721), (89, 2**89-1)):
        k, rem = divmod(q-1, 2*p)
        assert rem == 0 and pow(2, p, q) == 1
        _, factors = factor_interval(p, k-9, k+10, block_size=7)
        assert q in factors


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exponent', type=int)
    parser.add_argument('first_k', type=int)
    parser.add_argument('last_k', type=int)
    args = parser.parse_args()
    known_answers()
    now = monotonic()
    tested, factors = factor_interval(args.exponent, args.first_k, args.last_k)
    elapsed = monotonic() - now
    count = args.last_k - args.first_k + 1
    print(f'p={args.exponent} first_k={args.first_k} last_k={args.last_k} raw_k={count}')
    print(f'first_q={2*args.exponent*args.first_k+1} last_q={2*args.exponent*args.last_k+1}')
    print(f'sieve_limit=16384 powmod_count={tested} factors={factors}')
    print(f'wall_seconds={elapsed:.6f} raw_k_per_second={count/elapsed:.2f}')
