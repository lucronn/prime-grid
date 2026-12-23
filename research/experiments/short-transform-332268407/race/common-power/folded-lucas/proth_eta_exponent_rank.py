"""Check the exponent-rank obstruction for the canonical harmonic stage."""

import argparse
from hashlib import sha256
from itertools import product
from math import comb, gcd, isqrt, lcm, prod

from flint import fmpz, nmod_poly

from proth_eta_band34 import EXPONENT, UPPER
from proth_eta_chain import primes


WITNESS = 29
LAST_ELL = 4_295_060_933
DIGEST = "740a6302fcb68f51c5082582af8e5eda5f31a251b369191079e680e8c313be0a"


def suitable(ell):
    p = 2*ell+1
    if not fmpz(ell).is_prime() or not fmpz(p).is_prime():
        return False
    if pow(-2*WITNESS, ell, p) != 1:
        return False
    return all(pow(3, (ell-1)//int(r), ell) != 1 for r, _ in fmpz(ell-1).factor())


def check_primes():
    assert UPPER == 2**34 and EXPONENT == 332_192_807
    orders = [q for q in range(2**32+1, LAST_ELL+1, 12) if suitable(q)]
    selected = [2*q+1 for q in orders]
    assert len(orders) == 64 and orders[-1] == LAST_ELL
    assert sha256(b"".join(p.to_bytes(8, "little") for p in selected)).hexdigest() == DIGEST
    trial = primes(isqrt(selected[-1]))
    for ell, p in zip(orders, selected):
        assert all(ell % r and p % r for r in trial)
        assert 4*ell > UPPER and UPPER//2 < p < UPPER and p % 3 == 2
        assert pow(4, ell, p) == 1 and pow(4, 1, p) != 1
        assert pow(-WITNESS*pow(2, EXPONENT, p), ell, p) == 1
        assert (1+WITNESS*pow(2, EXPONENT, p)) % p
        # Check the order of 3 independently by stripping prime divisors.
        remaining = ell-1
        for r in trial:
            if r*r > remaining:
                break
            if remaining % r == 0:
                assert pow(3, (ell-1)//r, ell) != 1
                while remaining % r == 0:
                    remaining //= r
        if remaining > 1:
            assert pow(3, (ell-1)//remaining, ell) != 1
    modes = prod(q-1 for q in orders)
    assert modes > 2**2048 and prod(orders) < 2**2112
    print("Safe primes, endpoints, mixed modes in bits",
          len(selected), selected[0], selected[-1], modes.bit_length())


def cyclic_rank(values):
    """Rank of the cyclic shifts over F_3 by a polynomial gcd."""
    x = nmod_poly([0, 1], 3)
    return len(values)-nmod_poly(values, 3).gcd(x**len(values)-1).degree()


def small_controls():
    cutoff, start = 256, 5
    multipliers = (29, 59, 65)
    chosen = (179, 227)
    others = [q for q in primes(cutoff) if q not in chosen]
    stride = lcm(*(q-1 for q in others))
    batch = prod(1+(h << start) for h in multipliers)
    assert all(batch % p for p in others+list(chosen))
    assert comb(batch**2-1, cutoff) % batch**2 == 1
    hits = []
    for p in chosen:
        ell = p//2
        assert suitable(ell) and gcd(stride, ell) == 1
        table = []
        for s in range(ell):
            power = pow(2, start+2*stride*s, p)
            table.append(int(any((1+h*power) % p == 0 for h in multipliers)))
        assert table[0] == 0 and sum(table) == 3
        hits.append(table)

    # Direct binomials on small representatives of all local patterns.
    residues = {}
    for exponents in product(range(3), repeat=2):
        n = 257*prod(p**e for p, e in zip(chosen, exponents))
        flags = tuple(int(e > 0) for e in exponents)
        value = comb(n*n-1, cutoff) % (n*n)
        expected = 1+int(any(flags))*n*n-sum(n*n//p for p, f in zip(chosen, flags) if f)
        assert value == expected
        assert value % 3 == (2+sum(flags)-int(not any(flags))) % 3
        assert residues.setdefault(flags, value % 3) == value % 3

    period = prod(map(len, hits))
    signal, passed = [], []
    for s in range(period):
        flags = tuple(table[s % len(table)] for table in hits)
        signal.append(residues[flags])
        passed.append(int(not any(flags)))
    ranks = cyclic_rank(signal), cyclic_rank(passed)
    assert ranks == (period, period) and period == 10_057
    for base in (2, 3):
        width = 1
        while width <= start+2*stride*period:
            width *= base
        assert gcd(width, period) == 1
        first = (width+2*stride-1)//(2*stride)
        for a, j in ((first, 0), (first+37, 119), (first+period-1, period-1)):
            assert width <= 2*stride*a < 2*width
            exponent = width*2*stride*a+start+2*stride*j
            index = (width*a+j) % period
            flags = tuple(int(any((1+h*pow(2, exponent, p)) % p == 0
                                  for h in multipliers)) for p in chosen)
            assert signal[index] == residues[flags] and passed[index] == int(not any(flags))
    for prime in primes(cutoff):
        i = next(i for i, p in enumerate(chosen) if prime not in (p, p//2))
        step = prime**7*len(hits[1-i])
        ell = len(hits[i])
        s = step*(hits[i].index(1)*pow(step, -1, ell) % ell)
        assert signal[s % period] == passed[s % period] == 0
        assert (chosen[i]-1) % (prime**2)
    print("Toy period and cyclic ranks of canonical digit and pass bit", period, *ranks)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--archive", action="store_true", help="check the full 34-bit mask")
    args = parser.parse_args()
    check_primes()
    small_controls()
    if args.archive:
        from proth_eta_band34 import mask34, selected

        assert selected(mask34(), WITNESS//3) and WITNESS % 3 == 2
        print("Archived witness", WITNESS//3, WITNESS)
