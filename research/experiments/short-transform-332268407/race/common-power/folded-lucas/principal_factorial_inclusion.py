"""Test uniform rational times factorial selectors and bound their degrees."""

from functools import cache
from math import gcd, prod

from flint import fmpq, fmpq_mat, fmpz
import numpy as np

from principal_factorial_bases import M, T, W
from principal_factorial_screen import primes, remainder_tree


def valuation(n, p):
    assert n > 0
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def prime_in_progression(a, modulus, minimum):
    assert gcd(a, modulus) == 1
    p = minimum + 1 + (a - minimum - 1) % modulus
    while not fmpz(p).is_prime():
        p += modulus
    return p


def examples():
    profiles_checked = 0
    pairs_checked = 0
    balanced_failures = 0
    for w in (4, 6, 8, 12, 15, 16):
        profiles = (
            [(2*w, 0, 1), (w, 0, -2)],
            [(1, -1, 1), (w+1, 3, 1), (w+2, -2, -1)],
            [(w, 0, 1)],
            [(w, 0, -1)],
            [(w-1, 1, 1), (1, 0, 1)],
        )
        for h in range(1, w+1):
            if w % h:
                continue
            j = 1+2*h
            p = prime_in_progression(1, 4*h, max(2*w, h*h+1, 4*h))
            q = prime_in_progression(pow(j, -1, 4*h), 4*h,
                                     max(2*w*j//h+5, h*h+1, 4*h))
            prime_b = (p-1)//h
            composite_b = (j*q-1)//h
            assert prime_b % 4 == composite_b % 4 == 0
            assert h*prime_b+1 == p and h*composite_b+1 == j*q

            @cache
            def fact(n):
                return fmpz.fac_ui(n)

            def evaluate(b, profile):
                return prod(fmpq(fact(d*b+e))**a for d, e, a in profile)

            def order(x, r):
                return valuation(x.numerator, r)-valuation(x.denominator, r)

            for profile in profiles:
                slope = sum(d*a for d, _, a in profile)
                assert all(0 <= d*prime_b+e < p*p and 0 <= d*composite_b+e < q*q
                           for d, e, _ in profile)
                first = evaluate(prime_b, profile)
                second = evaluate(composite_b, profile)
                v = order(first, p)
                assert order(second, q)-v == slope*((j-1)//h)
                # Choose a rational prefactor with the forced pole order.
                lead = first*fmpq(prime_b**2+1)*fmpq(p)**(-v-1)
                test = second*fmpq(composite_b**2+1)*fmpq(q*j)**(-v-1)
                assert order(lead, p) == -1
                assert order(test, q) == -1+slope*((j-1)//h)
                if slope == 0:
                    assert order(test, q) == -1
                    balanced_failures += 1
                profiles_checked += 1

            central_p = fmpz.bin_uiui(2*w*prime_b, w*prime_b)
            central_q = fmpz.bin_uiui(2*w*composite_b, w*composite_b)
            assert (central_p+p) % (p*p) == 0
            assert (fmpq(central_p, p*p)+fmpq(1, p)).denominator == 1
            assert fmpq(central_q, (j*q)**2).denominator % q == 0
            fact.cache_clear()
            pairs_checked += 1
    print("prime-composite pairs, profiles, balanced failures",
          pairs_checked, profiles_checked, balanced_failures)


def shifted_units():
    """Check the leading units on a progression of odd composite cofactors."""
    profiles = [
        (0, 0, 0, 0),
        (-2, 1, 0, 0),
        (-3, 0, 1, 0),
        (-1, -1, 1, 0),
        (0, -2, 0, 1),
        (-1, 0, -1, 1),
    ]
    for powers in profiles:
        assert sum(i*a for i, a in enumerate(powers, 1)) == 0
    rows = []
    for t in range(1, 7):
        j = 1+4*t
        q = prime_in_progression(pow(j, -1, 8), 8, 4*j)
        # W=h=2, B=(jq-1)/2, S=BW.
        s = j*q-1
        assert s % 8 == 0
        row = []
        reduced = []
        expected = []
        for k in range(1, 5):
            value = fmpz.fac_ui(k*s)
            exponent = k*j-1
            unit, rem = divmod(value, fmpz(q)**exponent)
            assert rem == 0 and unit % q
            ratio = fmpz.fac_ui(k*j-1)//fmpz.fac_ui(k-1)
            assert (unit+ratio) % q == 0
            reduced.append(int(unit % q))
            expected.append(ratio)
        for powers in profiles:
            value = prod(fmpq(x)**a for x, a in zip(expected, powers))
            residue = prod(pow(x, a, q) for x, a in zip(reduced, powers)) % q
            assert (residue*value.denominator-(-1)**(sum(powers) % 2)*value.numerator) % q == 0
            row.append(value)
        rows.append(row)
    assert fmpq_mat(rows).det() != 0
    print("balanced unit matrix size, exact rank", len(rows), len(rows))


def actual_pairs():
    """Verify both h and W/h at the actual cutoff, by two residue paths."""
    small, trial = primes()
    odd = fmpz.primorial_ui(T)//2
    first = remainder_tree(trial, odd, include_power=True)
    independent_odd = prod(fmpz(prod(map(int, small[i:i+512])))
                           for i in range(0, len(small), 512))
    assert independent_odd == odd
    reverse = trial[::-1]
    second = remainder_tree(reverse, independent_odd)[::-1]
    second *= np.array([pow(2, M, int(q)) for q in trial], dtype=np.int64)
    second %= trial
    assert np.array_equal(first, second)
    assert len(trial) == 73586
    values = np.array([W % int(q) for q in trial], dtype=np.int64)
    large = values*first % trial
    pairs = []
    for h in range(1, 129):
        if W % h:
            continue
        # h*n_(W/h) = h+B*W. No trial prime divides h.
        if not np.any((1+h*first) % trial == 0) and not np.any((h+large) % trial == 0):
            pairs.append(h)
    assert len(pairs) == 98 and 1 in pairs
    assert len({r for h in pairs for r in (h, W//h)}) == 2*len(pairs)
    degree = sum(W//h-h for h in pairs)
    assert degree == 317307169527861116707928827428
    assert degree > 2**98
    print("surviving pairs, degree bound", len(pairs), degree)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    examples()
    shifted_units()
    actual_pairs()
