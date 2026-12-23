"""Check exact early signs on proved candidate progressions and natural controls."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import combinations, count
from math import comb, gcd, prod

from flint import fmpz
from gmpy2 import is_prime, jacobi, powmod

from gfn_early_sign import expected
from gfn_trinomial import insert
from structure import primes_through


SIEVE = prod(primes_through(4095))
CONTROLS = ((4, 4, 5, 100003, 384), (5, 4, 5, 1000003, 384),
            (4, 4, 7, 300001, 640), (5, 5, 11, 1500001, 640))
NATURAL = ((4, 4, 7, 600001, 1024), (5, 5, 11, 1800001, 1024))
WIDTH = 28
MISSING_BITS = (10, 16, 18, 19, 21)
MISSING_WORD = (1, -1, 1, -1, -1)
FLINT_SELECTIONS = (
    "aeb758acc5f4ee24f004b1b544574beb8f121435d5d66fcdde405e18770e2842",
    "8e5952a248075e231055ac4c67315611e129efc4d9e529525c1afca7f4cd0bdb",
    "0a97ae281f30d534174152349a19bee14ab71ed6e206a56b21f648b8ca143653",
    "6490d056e74bd35487dfa04efe057ea16afda4101cc16a75aa7faf9fc05abdea",
    "ddb77a11898f6b6d91e86be8862339bd728ccc42d9b762162323c52f4077c54e",
    "a8f5fd0bcc547e09364928f745fa8dc89318ccc56fd0c1ee2c2a1de807ff7021",
)


def predecessor(n, b):
    if not is_prime(n):
        return False
    # Since n-1 is a power of b, the prime support is exactly that of b.
    factors = [(int(p), int(e)) for p, e in fmpz(b).factor()]
    assert prod(p**e for p, e in factors) == b
    missing = {p for p, _ in factors}
    for a in range(2, 129):
        if powmod(a, n-1, n) != 1:
            return False
        missing = {p for p in missing if gcd(powmod(a, (n-1)//p, n)-1, n) != 1}
        if not missing:
            return True
    raise ArithmeticError("predecessor witness list exhausted")


def early_signs(b, r, u, shift, y, n):
    # Work directly with integer representatives, including negative inputs.
    values = [1-pow(b, i)*y for i in range(8)]
    for v in (2, r, 1 << shift, u, r*u):
        values.extend((1-v*y, 1+v*y, v-y, v+y))
    assert len(values) == WIDTH
    modulus = fmpz(n)
    signs = [int(fmpz(value).jacobi(modulus)) for value in values]
    zeros = [gcd(value, n) for value, sign in zip(values, signs, strict=True) if not sign]
    if zeros:
        assert all(divisor > 1 for divisor in zeros)
        return None, any(divisor < n for divisor in zeros), signs
    return sum(1 << i for i, sign in enumerate(signs) if sign < 0), False, signs


def panel(j, shift, r, start, quota, *, natural, flint, digest):
    length = 1 << (j-1)
    order = 2*length
    k = (shift*length-j)//2
    counts = Counter()
    keys, rows = [], []
    for u in count(start+(1-start) % 6, 6):
        if u % r == 0:
            continue
        b = (r*u) << shift
        n = b**length+1
        counts["inspected"] += 1
        if gcd(n, SIEVE) != 1:
            continue
        counts["sieved in"] += 1
        if not natural and not is_prime(n):
            continue
        prime = bool(fmpz(n).is_prime()) if flint else predecessor(n, b)
        if not natural and not prime:
            continue
        keys.append(u)
        counts["prime"] += prime
        assert (n-1) % (order << k) == 0 and n % 12 == 5
        y = int(powmod(3, (n-1)//(order << k), n))
        endpoint = pow(y, 1 << k, n)
        target = expected(b, n, j-1)
        euler = pow(endpoint, length, n)
        assert euler == powmod(3, (n-1)//2, n)
        counts["Euler pass"] += euler == n-1
        counts["exact pass"] += endpoint == target
        if prime:
            assert endpoint == target and endpoint*target % n != 1
            assert euler == n-1
            assert all(powmod(v, (n-1)//order, n) == 1 for v in (2, r, u))
        row, proper, signs = early_signs(b, r, u, shift, y, n)
        if (j, r) == (4, 7) and tuple(signs[i] for i in MISSING_BITS) == MISSING_WORD:
            counts["word prime" if prime else "word composite"] += 1
            if prime:
                assert natural and u == 620833
        if row is None:
            counts["zero prime" if prime else "zero composite"] += 1
            counts["proper gcd"] += proper
            assert not (prime and proper)
        else:
            rows.append(row)
        if len(keys) == quota:
            break
    actual = sha256(b"".join(x.to_bytes(8, "little") for x in keys)).hexdigest()
    assert actual == digest
    print("Natural" if natural else "Prime", (j, shift, r, k), keys[0], keys[-1],
          dict(counts), "usable", len(rows), digest)
    return keys, rows


def missing_witness():
    u = 601*1033
    b = 16*7*u
    n = b**8+1
    assert u == 620833 and pow(3, n-1, n) == 1
    for p in (2, 7, 601, 1033):
        assert fmpz(p).is_prime() and gcd(pow(3, (n-1)//p, n)-1, n) == 1
    assert fmpz(n).is_prime()
    y = pow(3, (n-1) >> 18, n)
    terms = (2-y, 1-16*y, 16-y, 16+y, 1+u*y)
    assert tuple(jacobi(v, n) for v in terms) == MISSING_WORD
    row, _, signs = early_signs(b, 7, u, 4, y, n)
    assert row is not None and tuple(signs[i] for i in MISSING_BITS) == MISSING_WORD
    print("New prime u B n y", u, b, n, y)
    return row


def columns(rows):
    return [sum(1 << i for i, row in enumerate(rows) if row >> bit & 1)
            for bit in range(WIDTH)]


def ranks(bits, n):
    basis = {}
    for col in bits:
        insert(col, basis)
    linear = len(basis)
    insert((1 << n)-1, basis)
    affine = len(basis)
    for first, second in combinations(bits, 2):
        insert(first & second, basis)
    return linear, affine, len(basis)


def coverage(bits, n, width):
    # Intersect the masks for width-1 positions and append each later column.
    histogram = [0]*(n+1)
    for prefix in combinations(range(len(bits)-1), width-1):
        blocks = [(1 << n)-1]
        for i in prefix:
            blocks = [part & mask for part in blocks for mask in (bits[i], ~bits[i])]
        for part in blocks:
            size = part.bit_count()
            for i in range(prefix[-1]+1, len(bits)):
                hits = (part & bits[i]).bit_count()
                histogram[hits] += 1
                histogram[size-hits] += 1
    assert sum(histogram) == (1 << width)*comb(len(bits), width)
    assert sum(v*i for i, v in enumerate(histogram)) == n*comb(len(bits), width)
    occupied = [i for i, v in enumerate(histogram) if v]
    print("Width cells missing min max", width, sum(histogram), histogram[0],
          min(occupied), max(occupied))
    return histogram[0]


def main():
    parser = ArgumentParser()
    parser.add_argument("--flint", action="store_true", help="repeat the original FLINT proof pass")
    args = parser.parse_args()
    used = set()
    witness = missing_witness()
    failed_gates = 0
    for i, control in enumerate(CONTROLS):
        keys, rows = panel(*control, natural=False, flint=args.flint, digest=FLINT_SELECTIONS[i])
        assert not used.intersection(keys)
        used.update(keys)
        bits = columns(rows)
        dimensions = ranks(bits, len(rows))
        print("Ranks", dimensions)
        fresh = control[-1] == 640
        assert dimensions[:2] == (28, 29)
        if fresh:
            assert dimensions[2] == 407
        missing = coverage(bits, len(rows), 5 if fresh else 4)
        failed_gates += missing > 0
        if control[:3] == (4, 4, 7):
            assert missing == 1
            assert coverage(columns(rows+[witness]), len(rows)+1, 5) == 0
        else:
            assert missing == 0
    for i, control in enumerate(NATURAL, len(CONTROLS)):
        keys, rows = panel(*control, natural=True, flint=args.flint, digest=FLINT_SELECTIONS[i])
        assert not used.intersection(keys)
        used.update(keys)
    print("Failed original coverage gates", failed_gates)
    assert failed_gates == 1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable prime controls")
    main()
