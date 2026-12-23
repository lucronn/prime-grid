"""One binary generating function carries the prime count and twelve power sums."""

from hashlib import sha256
from math import gcd, prod
from random import Random
from time import process_time

import numpy as np
from flint import ctx, fmpz

from proth_cm58renew import FIELD, RING
from proth_cm58wrappartition import FIRST, HIGH, N, SIZE, mask
from proth_eta_window import multiply

T = 15
L = 976
COUNT = 24
WIDTH = 30
MOMENTS = 12


def weight(i):
    return 1+sum(pow(i, j+1, FIELD) << (COUNT+WIDTH*j) for j in range(MOMENTS))


def decode(total):
    count = total % (1 << COUNT)
    if count > MOMENTS:
        return count, None
    if not count:
        return 0, []
    sums = [(total >> (COUNT+j*WIDTH)) % (1 << WIDTH) for j in range(count)]
    # Newton's identities in descending degree, as in the four-index decoder.
    coeffs = [1]
    for d in range(1, count+1):
        trace = sum(coeffs[d-j]*sums[j-1] for j in range(1, d+1))
        coeffs.append(-trace*pow(d, -1, FIELD) % FIELD)
    roots = RING(coeffs[::-1]).roots()
    ids = sorted(int(x) for x, e in roots if e == 1)
    assert len(ids) == count and ids[-1] < SIZE and sum(map(weight, ids)) == total
    return count, ids


def pole_degree(factors):
    return sum((p-1)*p**(j-1) for p, e in factors if p % 3 == 2 for j in range(e, 0, -2))


def gate(m, terms, t):
    """Single product gcd. terms contains pairs (label, pole multiplicity)."""
    selected = [n for n, u in terms if not (m & (u-1))]
    return (len(selected) % 2) ^ int(gcd(m, prod(selected)**t) % 3 == 2)


def poly_gcd(a, b):
    while b:
        while a.bit_length() >= b.bit_length():
            a ^= b << (a.bit_length()-b.bit_length())
        a, b = b, a
    return a


def literal(terms, t):
    """Form the actual binary fractions using periods, then reduce by polynomial gcd."""
    num, den = 0, 1
    expected = 0
    for n, u in terms:
        assert n % 3 == 2
        period = n**t << (u-1).bit_length()
        pattern = [int(gcd(j, n**t) % 3 == 1 and not (j & (u-1))) for j in range(period)]
        word = int.from_bytes(np.packbits(pattern, bitorder="little"), "little")
        den_i = 1+(1 << period)
        num = num ^ (num << period) ^ multiply(den, word, den.bit_length()+period)
        den ^= den << period
        expected += u*pole_degree([(int(p), e*t) for p, e in fmpz(n).factor()])
    actual = den.bit_length()-poly_gcd(num, den).bit_length()
    assert actual == expected
    samples = sum(gate(m, terms, t) << m for m in range(1024))
    assert multiply(samples, den, 1023) == num % (1 << 1024)
    return actual


def toy():
    examples = [([(11, 3), (17, 2), (35, 1)], 3), ([(5, 2), (11, 1), (17, 3)], 3)]
    rng = Random(1957)
    for _ in range(52):
        examples.append(([(n, rng.randint(1, 15)) for n in (17, 35, 41, 11, 53, 59)], 1))
    ranks = [literal(rows, t) for rows, t in examples]
    print("Literal binary fractions, sample coefficients, first two degrees",
          len(ranks), len(ranks)*1024, ranks[:2])


def scaled():
    """Use a factor oracle at a reduced exponent, keeping the prize-size code."""
    m = 395
    live = mask()
    primes = [54, 69, 353, 483, 770, 851, 910, 1120, 1164, 1253, 1844, 1971]
    small = {41165473:402869251, 10036025:402879647, 35589779:402910771,
             61720044:402928387, 29319318:402967919, 25196236:403099799,
             64135965:403145759, 62672692:403315567}
    contributions = {}
    previous = 1
    for i in sorted(primes+list(small)):
        k = 29*(FIRST+6*i)**2
        n = 1+(k << m)
        assert live[i] and gcd(n, previous) == 1
        previous *= n
        assert bool(fmpz(n).is_prime()) == (i in primes)
        assert (pow(3, (n-1)//2, n) == n-1) == (i in primes)
        factors = [n] if i in primes else [small[i], n//small[i]]
        assert prod(factors) == n and len(set(factors)) == len(factors)
        assert all(p > HIGH and fmpz(p).is_prime() for p in factors)
        u = (weight(i) << L)//k**T
        contributions[i] = u*pole_degree([(p, T) for p in factors])
    rng = Random(388)
    all_ids = sorted(contributions)
    scale = 1 << (m*T+L)
    d = sum(contributions.values())
    print("Scaled degree bits, SHA-256", d.bit_length(),
          sha256(d.to_bytes((d.bit_length()+7)//8, "little")).hexdigest())
    print("Pre-rounding error", (d-scale*sum(map(weight, primes)))/scale)
    for case in range(201):
        subset = [i for i in all_ids if not case or rng.getrandbits(1)]
        degree = sum(contributions[i] for i in subset)
        count, found = decode((degree+scale//2)//scale)
        reference = sorted(set(subset).intersection(primes))
        assert count == len(reference) and found == reference
    print("Checked full rank model with twelve primes and 200 subsets")


if __name__ == "__main__":
    ctx.threads = 1
    begin = process_time()
    assert FIELD > SIZE and fmpz(FIELD).is_prime()
    assert MOMENTS*FIELD < 1 << WIDTH and N < 1 << COUNT
    assert 63*T+COUNT-L == -7 and COUNT+WIDTH*MOMENTS == 384
    assert 2**28 < HIGH and 2+COUNT+384-28*T == -10
    toy()
    scaled()
    print("CPU", process_time()-begin)
