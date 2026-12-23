"""Finite matrix tails and an explicit collision for the common Lucas product."""

from itertools import product
import json
from math import gcd, lcm, prod
from pathlib import Path
import sys
from time import perf_counter, process_time

from flint import ctx, fmpz, nmod_mat

from product import prime_product, progression, trace


HERE = Path(__file__).resolve().parent
FINGERPRINT = 2_000_000_579
FIELDS = (2, 3, 5, 7, 998_244_353, 1_004_535_809, 2_013_265_921, FINGERPRINT)


def valuation_two(n):
    return (n & -n).bit_length()-1


def tail_bound(p, d):
    if p == 2:
        return (d-1).bit_length()
    if d == 1:
        return valuation_two(p-1)
    return max(valuation_two(p-1), valuation_two(p+1))+d.bit_length()-1


def first_periodic_index(matrix, dyadic):
    """Find the first repeated state by direct matrix operations."""
    seen = {}
    state = matrix if dyadic else matrix**0
    while True:
        key = tuple(map(int, state.entries()))
        if key in seen:
            return seen[key]
        seen[key] = len(seen)
        state = state*state if dyadic else state*matrix


def check_field(p, d):
    max_plain = max_dyadic = count = 0
    limit = tail_bound(p, d)
    for entries in product(range(p), repeat=d*d):
        matrix = nmod_mat(d, d, list(entries), p)
        plain = first_periodic_index(matrix, False)
        dyadic = first_periodic_index(matrix, True)
        assert plain <= d and dyadic <= limit
        max_plain = max(max_plain, plain)
        max_dyadic = max(max_dyadic, dyadic)
        count += 1
    assert count == p**(d*d) and max_plain == d
    return dict(p=p, dimension=d, count=count, plain_max=max_plain,
                dyadic_max=max_dyadic, dyadic_bound=limit)


def sharpness():
    """Multiplication by X in F_p[X]/(X^d-X^(d/2)-1)."""
    p = 2**31-1
    assert fmpz(p).is_prime() and pow(5, (p-1)//2, p) == p-1
    results = []
    for a in range(1, 6):
        d = 2**a
        matrix = nmod_mat(d, d, p)
        for column in range(d-1):
            matrix[column+1, column] = 1
        matrix[0, d-1] = matrix[d//2, d-1] = 1
        identity = matrix**0
        half = matrix**(d//2)
        assert half*half == half+identity
        bound = tail_bound(p, d)
        assert bound == 31+a
        state = matrix
        for _ in range(bound-1):
            state = state*state
        assert state == -identity and state*state == identity
        results.append([d, bound])
    return results


def totient(n):
    factors = [(int(p), e) for p, e in fmpz(n).factor()]
    assert all(fmpz(p).is_prime() for p, _ in factors)
    assert prod(p**e for p, e in factors) == n
    return prod((p-1)*p**(e-1) for p, e in factors)


def reduced_exponent(p, e):
    """Preserve B^(2^e) for any two-by-two matrix, including singular B."""
    assert e >= 1
    period = p*(p*p-1)
    return 2+(pow(2, e, period)-2) % period


def collision(first):
    m, length = 36, 8
    e = m-2
    multipliers = [first+6*j for j in range(length)]
    inputs = [(k << m)-1 for k in multipliers]
    primes = [j for j, n in enumerate(inputs) if fmpz(n).is_prime()]
    assert primes == [0]
    modulus = prod(inputs)
    hit = prime_product(m, first, 2, 2, range(length))
    assert hit == inputs[0] and hit % FINGERPRINT != 1

    # The old block's factors construct a witness to ambiguity in the small
    # example. No factorization of a prize-size block is used here.
    divisors = {int(p) for n in inputs for p, _ in fmpz(n).factor()}
    phi = modulus
    for p in divisors:
        assert fmpz(p).is_prime()
        phi = (phi//p)*(p-1)
    shift = phi
    for p in FIELDS:
        assert fmpz(p).is_prime()
        period = p*(p*p-1)
        assert valuation_two(period) <= e
        odd = period >> valuation_two(period)
        shift = lcm(shift, period, totient(odd))

    later = m+shift
    assert later > m and later % 2 == 0 and pow(2, shift, modulus) == 1
    for n, k in zip(inputs, multipliers, strict=True):
        assert (pow(2, later, n)*k-1) % n == 0
    # At the later time, the old block also gives gcd one. Check at every
    # prime divisor using a Lucas ladder, independently of the order proof.
    for p in divisors:
        x = trace(4, reduced_exponent(p, later-2), p)
        assert prod(progression(x, first, 6, length, p)) % p != 0

    observations = []
    for p in FIELDS:
        assert later % p == m % p and pow(2, later, p) == pow(2, m, p)
        assert all((pow(2, later, p)*k-1-n) % p == 0
                   for n, k in zip(inputs, multipliers, strict=True))
        assert reduced_exponent(p, later-2) == reduced_exponent(p, e)
        x = trace(4, 2**e, p)
        assert trace(4, reduced_exponent(p, later-2), p) == x
        values = progression(x, first, 6, length, p)
        assert values == [trace(4, 2**e*k, p) for k in multipliers]
        observations.append(dict(p=p, trace=x, product=prod(values) % p))
    survivors = [j for j, n in enumerate(inputs) if gcd(n, 2*3*5*7) == 1]
    return dict(m=m, later_m=str(later), first=first, length=length, survivors=survivors,
                prime_indices=primes, old_prime_product=str(hit),
                fingerprints=[hit % FINGERPRINT, 1], parities=[1, 0],
                old_prime_divisors=len(divisors), shared_observations=observations)


def target(m):
    e = m-2
    exponent = e-31+1
    assert e == 332_192_806 and exponent == 332_192_776
    # For d = 2^exponent - 1 and d = 2^exponent, respectively.
    assert 31+(exponent-1) == e < 31+exponent
    return dict(m=m, observation_index=e, plain_min_dimension=e+1,
                dyadic_min_dimension_power_of_two=exponent)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record for the first run only")
    ctx.threads = 1
    start, cpu = perf_counter(), process_time()
    sieve = json.loads((HERE/"sieve.json").read_bytes())
    cases = [(2, 2), (2, 3), (3, 2), (5, 2), (7, 2)]
    result = dict(fields=[check_field(p, d) for p, d in cases],
                  sharp_dyadic_tails=sharpness(), collision=collision(sieve["k0"]),
                  target=target(sieve["m"]))
    path = HERE/"orbit_bank.json"
    if sys.argv[1:]:
        with path.open("x") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    assert json.loads(path.read_bytes()) == result
    print(json.dumps(result, indent=2))
    print(f"Replay: {perf_counter()-start:.3f} s wall, {process_time()-cpu:.3f} s CPU")


if __name__ == "__main__":
    main()
