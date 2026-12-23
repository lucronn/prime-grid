"""Small characteristic projections and digit-section limits for the pooled count."""

from math import gcd, isqrt, prod
from statistics import median
from time import process_time

from flint import ctx, fmpz, nmod_mat

from proth_cm58wrapmoment import HIGH, M, divisor_table, parts, proth, short_pools


ELL = 16_776_989


def constants():
    assert all(8 * (M + lo - 4) % 3 == 1 for lo in (28, 46))
    assert fmpz(ELL).is_prime() and fmpz(4_194_247).is_prime()
    assert ELL - 1 == 4 * 4_194_247
    assert all(pow(2, (ELL - 1) // p, ELL) != 1 for p in (2, 4_194_247))
    assert (M + 63) // 29 < ELL - 1 < HIGH
    for d in (8, 1 << 36):
        for lo in (28, 46):
            for t in (d * (M + lo - 4), d * (M + lo - 3)):
                assert all(pow(2, t, p) == 1 for p in (3, 5, 17))
    assert 2**14 < 7**5 and 7**100 < 2**281
    assert 2 + 2 * 59_000_000 * 281 // 100 < M
    print("Exact order, maximum number of distinct prime factors", ELL - 1, (M + 63) // 29)


def small_residue(n):
    """Sum both members of each pair of coprime divisors, with n odd and >1."""
    value = 1 + n * n
    for d in range(3, isqrt(n) + 1, 2):
        if n % d == 0:
            other = n // d
            if gcd(d, other) == 1:
                value += d * d + other * other
    return value % 7


def exact_residue(n):
    value = 2
    for d in range(3, isqrt(n) + 1, 2):
        if n % d == 0 and gcd(d, n // d) == 1:
            value += 2
    return value % ELL


def reference(n):
    return prod(1 + pow(p, 2 * a, 7) for p, a in parts(n)) % 7


def comparison(n):
    return int(reference(n) == (n * n + 1) % 7)


def general_checks():
    counts = [0, 0, 0]
    for n in range(3, 5000, 2):
        fs = parts(n)
        assert reference(n) == small_residue(n)
        assert exact_residue(n) == 2**len(fs)
        if n % 7 == 0:
            continue
        unit = small_residue(n) * pow(n, -4, 7) % 7
        a = sum(pow(p, 2 * e, 7) == 1 for p, e in fs)
        assert unit == (2**a * (-1)**(len(fs) - a)) % 7
        if len(fs) <= 2:
            assert comparison(n) == (len(fs) == 1)
        counts[min(len(fs), 3) - 1] += 1
    print("Odd controls coprime to seven by omega=1,2,3+", counts)


def group_collision():
    groups = ((2_129_921, 3_112_961, 4_882_433), (2_523_137, 3_309_569, 7_045_121))
    t = 136
    d = 1 << 36
    odd = 3 * 5 * 7 * 17
    readings = []
    for group in groups:
        h = prod(group)
        assert all(gcd(n, h // n) == 1 for n in group)
        k = [(n - 1) >> 15 for n in group]
        assert all(n == 1 + (a << 15) and n % 24 == 17 and 64 <= a < 256
                   for n, a in zip(group, k, strict=True))
        count = prod(int(divisor_table(n, 8, full_powers=True)(1 << t)) for n in group)
        assert count % 7 == 6 and h % odd == 1193 and prod(map(exact_residue, group)) == 64
        assert prod(map(small_residue, group)) % 7 == 6
        powers = [p**a for n in group for p, a in parts(n)]
        assert len(powers) == 6 and min(powers) > 64
        row = [h % (odd << 15)]
        for dimension, time, bits in ((8, t, 30), (d, 17*d, 228), (d, 18*d, 228)):
            modulus = odd << bits
            value = prod(pow(q, dimension, modulus) - 1 + pow(2, time, modulus)
                         for q in powers) % modulus
            assert value % (1 << bits) == 0
            if dimension == 8:
                assert value == count % modulus
            row.append(value)
        readings.append(row)
        length = count.bit_length() - 1
        print("Group, k, exponent, reduced exponent, prime flags",
              group, k, length, length % t, list(map(proth, group)))
        assert (min(length % t, t - length % t) > 15) == any(map(proth, group))
    assert readings[0] == readings[1]
    print("Common residues modulo odd product", [x % odd for x in readings[0]])


def benchmark():
    groups = short_pools()
    values = [n for _, pool in groups for n in pool]
    truth = [bool(fmpz(n).is_prime()) for n in values]
    assert all(gcd(n, 7 * ELL) == 1 for n in values)
    assert truth == list(map(proth, values))
    for name, test, repeats in (
        ("Three-bit residue", lambda n: small_residue(n) == (n * n + 1) % 7, 3),
        ("Exact residue", lambda n: exact_residue(n) == 2, 3),
        ("Direct Proth", proth, 50),
    ):
        samples = []
        for _ in range(3):
            start = process_time()
            for _ in range(repeats):
                flags = list(map(test, values))
            samples.append((process_time() - start) / repeats)
        assert all(flag or not prime for flag, prime in zip(flags, truth, strict=True))
        errors = [n for n, flag, prime in zip(values, flags, truth, strict=True) if flag != prime]
        assert errors == ([2_129_921] if name == "Three-bit residue" else [])
        print(name, "total, passed, false positives, median CPU ms",
              len(values), sum(flags), errors, round(1000 * median(samples), 5))


def residue_rank():
    p, q = 89, 7**5
    assert 2 * p * p < q
    offsets = list(range(1, 2 * p, 2))
    rows = []
    for a in offsets:
        j = -a * pow(q, -1, p) % p
        if j % 2:
            j += p
        if j == 0:
            j = 2 * p
        if (q * j + a) % (p * p) == 0:
            j += 2 * p
        assert 0 < j <= 4 * p
        row = []
        for b in offsets:
            x = q * j + b
            assert p * x < 3 * q * q and x % 2 == 1
            value = (reference(p * x) - (p * p + 1) * reference(x)) % 7
            assert (value != 0) == (a == b)
            row.append(value)
        rows.append(row)
    rank = nmod_mat(rows, 7).rank()
    assert rank == p
    print("Residue rank, matrix entries checked", rank, p * p)


def decision_rank():
    p, r, q = 1009, 673, 7**14
    stride = 168 * r
    assert q > stride * p**2 and p % 168 == r % 168 == 1
    assert all(fmpz(z).is_prime() for z in (113, p, r))
    offsets = [1 + stride * i for i in range(p)]
    assert len(set(b % p for b in offsets)) == p
    assert all(b % r == 1 and b % 168 == 1 for b in offsets)
    peak = 0
    for i, a in enumerate(offsets):
        u = a * pow(113 * p, -1, q) % q
        u += q * ((1 - u) * pow(q, -1, 24) % 24)
        while u in (113, p, r) or not fmpz(u).is_prime():
            u += 24 * q
        x = 113 * p * u
        j, rem = divmod(x - a, q)
        assert j >= 0 and rem == 0 and x % r and x % 168 == 113
        assert comparison(p * x) == 0 and comparison(r * x) == 1
        # Every off-diagonal pair has equal comparison bits by coprimality.
        # Factor one off-diagonal example per row as an independent spot check.
        y = q * j + offsets[(i + 1) % p]
        assert gcd(y, p * r) == 1 and comparison(p * y) == comparison(r * y)
        peak = max(peak, (p * (q * j + offsets[-1])).bit_length())
    print("Decision rank, verified diagonals and off-diagonal samples, max input bits",
          p, p, p, peak)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    constants()
    general_checks()
    group_collision()
    benchmark()
    residue_rank()
    decision_rank()
    print("CPU", process_time() - start)
