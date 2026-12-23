"""Exact fourth-root verification for high powers of even GFN bases."""

import sys
from math import isqrt, prod
from operator import index
from pathlib import Path

from flint import arb, ctx, fmpz
from gmpy2 import iroot, mpz, powmod

from grid_external_reuse import LIMIT, read_bases
from grid_heritage_adaptive import complements


def covered(b, length):
    if b < 2 or b % 2 or b % 3 == 0 or length < 64 or length & (length - 1):
        return False
    a = (b & -b).bit_length() - 1
    return b.bit_length() <= a * length // 4 and not iroot(b, 3)[1]


def order_parts(b):
    """Odd primary parts of the final order. Only the small base is used."""
    primes = [int(p) for p, _ in fmpz(b).factor() if p > 2]
    parts = []
    for p in primes:
        value = p
        while value < 2**130:
            value *= p
        parts.append(value)
    return 2 * prod(primes), parts


def verify(b, length, supplied):
    """Validate an untrusted checkpoint, independently of its original seed."""
    b, length, y = map(index, (b, length, supplied))
    if not covered(b, length) or b >= 2**21:
        return False
    f = mpz(b) ** length
    n = f**4 + 1
    if not 0 < y < n:
        return False
    radical, parts = order_parts(b)
    z = powmod(y, f // radical, n)
    if powmod(z, prod(parts), n) != n - 1:
        return False
    if not parts:
        return True
    differences = mpz(1)
    for residue in complements(n, z, parts):
        differences = differences * (residue + 1) % n
    return differences != 0


def produce(b, length, multiplier):
    """Generate the checkpoint for the base 3 times a square."""
    radical, parts = order_parts(b)
    f = mpz(b) ** length
    odd_extra = 2 * prod(parts) // radical
    exponent, remainder = divmod(f**3, odd_extra)
    assert remainder == 0
    return powmod(3 * mpz(multiplier) ** 2, exponent, f**4 + 1)


def full_order_control(b, length):
    """Euler rejection or an independent full-order proof with the entire N-1."""
    n = fmpz(b) ** (4 * length) + 1
    if pow(fmpz(3), (n - 1) // 2, n) != n - 1:
        return False
    assert pow(fmpz(3), n - 1, n) == 1
    for p, _ in fmpz(b).factor():
        assert n.gcd(pow(fmpz(3), (n - 1) // p, n) - 1) == 1
    return True


def test_certificates():
    counts = hits = corrupted = 0
    for b, length in [(b, 64) for b in range(2, 1025, 2)] + [(46, 128)]:
        if not covered(b, length):
            continue
        expected = full_order_control(b, length)
        y = produce(b, length, 1)
        assert verify(b, length, y) == expected
        counts += 1
        if expected:
            hits += 1
            n = b ** (4 * length) + 1
            # Checkpoints with too little order at two or an odd prime.
            for bad in (0, 1, n - 1, n, -y, y * y % n):
                assert not verify(b, length, bad)
                corrupted += 1
            for part in order_parts(b)[1]:
                assert not verify(b, length, powmod(y, part, n))
                corrupted += 1
            print("Prime control b, L, bits", b, length, n.bit_length())
    assert hits == 5
    print("Labels, primes, rejected invalid certificates", counts, hits, corrupted)


def test_splits():
    """Compare the descent with direct searches of 1+aF up to the square root."""
    found = set()
    expected = set()
    for f in range(2, 2049):
        n = f**4 + 1
        if any(n % (1 + a * f) == 0 for a in range(1, f)):
            found.add(f)
    for root in range(2, 2049):
        t = root * root
        left, right = root, t * root
        while right <= 2048:
            assert left**2 + right**2 == t * (1 + left * right)
            expected.add(right)
            left, right = right, t * right - left
    assert expected == found
    print("All split parameters through 2048", sorted(found))
    assert not covered(8, 64)
    f = 8**64
    assert (f**4 + 1) % (1 + 2**256) == 0


def records():
    folder = Path(__file__).resolve().parents[2] / "gfn24"
    sys.path.insert(0, str(folder / "products"))
    import run as archive

    small, ordinary, logs, digest = archive.reference.history()
    assert len(logs) == 10 and logs[-1]["stop_k"] * archive.stride == LIMIT
    assert digest == "faaaa31788434999dbc1f0cbd325b5ad40baad1b34b8b269dd9fb1f7d167e19b"
    assert all(1088**2 in row["survivors"] for row in logs)
    failures = dict(small)
    for row in logs:
        for b, divisors in row["factors"].items():
            failures[int(b)] = divisors[0]
    assert (len(ordinary), len(failures)) == (96, 104)
    packed, excluded, bands, last = archive.history()
    assert last == "feaf775a0da9881553d7b783e6777925a6e8124639045c9da7fee147852b5829"
    assert len(bands) == 11 and bands[-1]["stop_k"] * archive.stride == LIMIT
    _, checked, earlier = read_bases()
    assert packed.keys() == checked and excluded == earlier
    assert not (set(ordinary) | failures.keys()) & (packed.keys() | excluded.keys())
    failures.update(excluded)
    live = set(ordinary) | packed.keys()
    assert (len(live), len(failures)) == (6688, 8114)
    assert all(covered(b, 2**22) and b < 2**21 for b in live)
    assert max(len(order_parts(b)[1]) for b in live) == 5
    source = sorted(isqrt(b) for b in live | failures.keys() if isqrt(b) ** 2 == b)
    assert len(source) == 13
    kept = [v for v in source if v * v in live]
    assert kept == [1088, 1100, 1120, 1160]
    for v in source:
        if v not in kept:
            divisor = failures[v * v]
            assert fmpz(divisor).is_prime()
            assert pow(v, 2**25, divisor) == divisor - 1
            print("Excluded alias and divisor", v, divisor)
    print("Surviving aliases, total covered, maximum odd support", kept, len(live), 5)
    for b in kept:
        length = 2**23
        assert covered(b, length)
        radical, parts = order_parts(b)
        log_b = arb(b).log() / arb(2).log()
        digits = (4 * length * arb(b).log() / arb(10).log()).floor().unique_fmpz() + 1
        main = (
            (length * log_b - arb(radical).log() / arb(2).log()).floor().unique_fmpz()
        )
        if b == 1088:
            log_17 = arb(17).log() / arb(2).log()
            prefix = (3 * length * log_b - 31 * log_17).floor().unique_fmpz()
            euler = (4 * length * log_b - 1).floor().unique_fmpz()
            assert (prefix, main, euler) == (253859187, 84619766, 338479084)
            print(
                "Producer, verifier, terminal, Euler squares", prefix, main, 128, euler
            )
        print(
            "Base, digits, radical, final parts, main squares",
            b,
            digits,
            radical,
            parts,
            main,
        )
    assert order_parts(1088) == (34, [17**32])


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    records()
    test_splits()
    test_certificates()
