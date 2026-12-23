"""Check the unweighted Riesel parity filter on small blocks and its target bounds."""

import json
from math import comb, isqrt, prod
import os
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)


def tuple_count(m, first, length, s):
    """Count a<b, ab w² in the progression by interval lengths alone."""
    power = 1 << m
    assert m >= 4 and m % 2 == 0 and first % 6 == 5
    assert s >= 1 and length >= 1 and first + 6*(length-1) < power - 1
    low = first*power - 1
    step = 6*power
    high = low + (length-1)*step
    root = isqrt(high)

    def layer(i, w):
        total = 0
        if i < s:
            # Each path represents one ordered choice of c_1, ..., c_(s-1).
            for c in range(1, root//w + 1, 2):
                next_w = w * c**(1 << (i-1))
                if next_w > root:
                    break
                if c % 3:
                    total += layer(i+1, next_w)
            return total
        for a in range(1, root//w + 1, 2):
            if a % 3 == 0:
                continue
            g = a*w*w
            lower = max(a, (low-1)//g)
            upper = high//g
            if lower < upper:
                residue = low * pow(g, -1, step) % step
                total += (upper-residue)//step - (lower-residue)//step
        return total

    return layer(1, 1)


def exponents(n):
    """Trial division for the independent reference calculations."""
    powers = []
    for q in range(3, isqrt(n)+1, 2):
        if q*q > n:
            break
        if n % q:
            continue
        e = 0
        while n % q == 0:
            e += 1
            n //= q
        powers.append(e)
    if n > 1:
        powers.append(1)
    return powers


def check_block(m):
    multipliers = range(5, (1 << m)-1, 6)
    length = len(multipliers)
    counts = [tuple_count(m, 5, length, s) for s in range(1, 5)]
    high = (multipliers[-1] << m) - 1
    assert 5**16 > high

    # Direct local coefficient expansion using coin denominations 1,1,2,4,8.
    coefficients = [1] + [0]*15
    for degree in (1, 1, 2, 4, 8):
        for e in range(degree, len(coefficients)):
            coefficients[e] += coefficients[e-degree]
    assert all(value % 2 == 0 for value in coefficients[1:])
    prime_count = ordered_count = 0
    for k in multipliers:
        n = (k << m) - 1
        powers = exponents(n)
        prime = powers == [1]
        prime_count += prime
        local = prod(coefficients[e] for e in powers)
        assert local % 4 == 2*prime
        ordered_count += local
        matches = []
        for ell in PRIMES:
            tau = prod(comb(ell+e-1, e) for e in powers)
            matches.append(tau % (ell*ell) == ell)
        assert all(matches) == prime
    assert ordered_count == 2*counts[-1]
    assert counts[-1] % 2 == prime_count % 2
    return dict(m=m, positions=length, primes=prime_count, counts_s1_to_s4=counts)


def target():
    sieve = json.loads((HERE.parent / "folded-lucas" / "sieve.json").read_text())
    assert sieve["trial_limit"] == sieve["count"] == 1 << 27
    assert sieve["m"] == 332192808 and sieve["k0"] == (1 << 30)+1
    assert sieve["k0"] + 6*(sieve["count"]-1) < 1 << 31
    bits = sieve["m"] + 31
    max_power = (bits-1)//27
    full_bound = (bits-1)//2
    assert max_power.bit_length() == 24 and full_bound.bit_length() == 28
    assert all(all(p % d for d in range(2, isqrt(p)+1)) for p in PRIMES)
    assert prod(PRIMES[:-1]) <= max_power**2//4 < prod(PRIMES)
    return dict(survivors=sieve["survivors"], exponent_sum_bound=max_power,
                screened_factors=25, full_factors=29,
                pair_product_bound=max_power**2//4, primorial=prod(PRIMES),
                ordinary_degrees=PRIMES, scan_exponent_lower=(bits-1)//2-2)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("run with assertions enabled and at most --record")
    os.nice(19)
    blocks = [check_block(m) for m in range(6, 15, 2)]
    exceptions = []
    for m, k, q, power, p in ((4, 11, 5, 2, 7), (14, 3803, 7, 4, 25951)):
        n = (k << m)-1
        assert n == q**power*p and exponents(p) == [1]
        short_s = power.bit_length()-1
        before = tuple_count(m, k, 1, short_s)
        after = tuple_count(m, k, 1, short_s+1)
        assert before % 2 == 1 and after % 2 == 0
        exceptions.append(dict(n=n, q=q, power=power, p=p, before=before, after=after))
    result = dict(target=target(), blocks=blocks, exceptions=exceptions)
    encoded = json.dumps(result, indent=2) + "\n"
    path = HERE / "result.json"
    if sys.argv[1:]:
        with path.open("x") as output:
            output.write(encoded)
    assert path.read_text() == encoded
    print(encoded, end="")


if __name__ == "__main__":
    main()
