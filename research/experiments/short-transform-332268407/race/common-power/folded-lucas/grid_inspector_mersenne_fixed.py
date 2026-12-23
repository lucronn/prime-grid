"""Reflect the scale-two lookup list, then sieve its upper half across all exponents."""

import resource
from collections import Counter
from hashlib import sha256
from math import isqrt
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

import gmpy2 as g
from flint import ctx, fmpz

from grid_inspector_mersenne_bins import inverse_table
from grid_inspector_mersenne_cubic import indicator, indices

P_MIN = 332_192_831
P_MAX = 500_000_117
ROOT_DIGEST = "54dc8e827c1b3004a4b89a2f58f5fd2a67b80f78e3205a27f4eead44d2043149"


def normalize(x):
    assert x % 3
    return x if x % 3 == 1 else -x


def points(m):
    total = 3 * m
    for z in range(4, isqrt(total) + 1, 4):
        rest = total - z * z
        for y in range(2, isqrt(rest) + 1, 4):
            x = isqrt(rest - y * y)
            if x * x + y * y == rest:
                yield normalize(x), normalize(y), normalize(z)


def reflect(point):
    x, y, z = point
    t = sum(point) // 3
    assert sum(point) == 3 * t and t % 6 == 1
    return 2 * t - x, 2 * t - z, 2 * t - y


def binary_points(m):
    for z in range(4, isqrt(5 * m // 2) + 1, 4):
        rest = 5 * m - 2 * z * z
        u = isqrt(rest // 3)
        if 3 * u * u == rest:
            yield u, z


def lookup_checks(max_r=8):
    size = 5 * 4**max_r
    b = inverse_table(size)
    u = indicator(size, indices(size, 1))
    table = b.pow_trunc(5, size).mul_low(u, size)
    totals = Counter()
    for r in range(max_r + 1):
        p = 2 * r + 3
        m = 2**p - 1
        triples = set(points(m))
        fixed = set()
        for point in triples:
            other = reflect(point)
            assert other in triples and reflect(other) == point
            if other == point:
                t, y, z = point
                assert (t - z) % 3 == 0
                v = (t - z) // 3
                assert y == t + 3 * v and t * t + 6 * v * v == m
                fixed.add((abs(t + 2 * v), abs(z)))
            elif (point[2] & -point[2]) != (other[2] & -other[2]):
                totals["cross"] += 1
        assert fixed == set(binary_points(m))
        assert len(fixed) == sum(
            isqrt(m - 6 * v * v) ** 2 == m - 6 * v * v
            for v in range(1, isqrt(m // 6) + 1, 2)
        )
        assert len(fixed) % 2 == sum(m % d == 0 for d in range(1, isqrt(m) + 1)) % 2
        counts = Counter((z & -z).bit_length() - 3 for _, z in fixed)
        original = Counter((z & -z).bit_length() - 3 for x, y, z in triples)
        for j in range(r + 1):
            assert original[j] % 2 == b[4**r - 1 - 2 * ((4**j - 1) // 3)]
            assert counts[j] % 2 == table[5 * 4**r - 1 - 4 ** (j + 1)]
            totals["pairs of lookups"] += 1
        totals["triples"] += len(triples)
        totals["fixed"] += len(fixed)
    print("Reflection totals", dict(totals))


def lift(bits):
    """Root 1 mod 8 with 15*y^2+1 divisible by 2^(bits+1)."""
    if bits <= 3:
        return g.mpz(1)
    n = bits // 2 + 1
    y = lift(n)
    correction = (15 * (y * y) + 1) >> (n + 1)
    return y + (g.f_mod_2exp(y * correction, bits - n) << n)


def root_bytes(bits):
    root = g.f_mod_2exp(5 * lift(bits), bits)
    # Independently check 3*root^2+5, avoiding the unnecessary upper square.
    shift = bits // 2 + 1
    lower = g.f_mod_2exp(root, shift)
    upper = root >> shift
    base = 3 * (lower * lower) + 5
    assert g.bit_scan1(base) >= shift
    residual = (base >> shift) + 6 * (lower * upper)
    assert g.bit_scan1(residual) >= bits + 1 - shift
    return root.to_bytes((bits + 7) // 8, "little")


def sieve(binary, raw, lo, hi):
    size = 4 * (hi // 16 + 1)
    data = f"{lo} {hi}\n".encode() + raw[:size].ljust(size, b"\0")
    cmd = run([str(binary)], input=data, capture_output=True, check=True)
    log = cmd.stderr.decode()
    print(log.splitlines()[-1])
    masks = {
        int(l): int(mask)
        for l, mask in (line.split() for line in cmd.stdout.splitlines())
    }
    return masks, log


def small_masks(raw):
    """Check the native phase tables against ordinary integers for every small pair."""
    tests = [q for q in range(7, 252) if fmpz(q).is_prime()]
    squares = {q: {pow(z, 2, q) for z in range(q)} for q in tests}
    root = int.from_bytes(raw[:250], "little")
    out = {}
    for l in range(2, 1001):
        stride = 4**l
        rem = root % stride
        assert (3 * rem * rem + 5) % (2 * stride) == 0
        mask = 0
        for i, n in enumerate((-2, -1, 0, 1, -1, 0)):
            k = 2 * l - int(i >= 4)
            m = 2 ** (2 * k + 1) - 1
            u = rem + n * stride
            z2 = (5 * m - 3 * u * u) // 2
            if all(z2 % q in squares[q] for q in tests):
                mask |= 1 << i
        if mask:
            out[l] = mask
    return out


def replay():
    low = (P_MIN + 1) // 4
    high = (P_MAX + 1) // 4
    assert 4 * low - 1 == P_MIN and 4 * high + 1 == P_MAX
    for n in range(332_192_807, P_MIN, 2):
        assert not fmpz(n).is_prime()
    assert fmpz(P_MIN).is_prime() and fmpz(P_MAX).is_prime()
    with TemporaryDirectory() as folder:
        binary = Path(folder) / "fixed"
        reverse = Path(folder) / "reverse"
        source = Path(__file__).with_suffix(".cpp")
        audit = source.with_stem(source.stem + "_check")
        for path, executable in ((source, binary), (audit, reverse)):
            run(
                ["c++", "-O3", "-std=c++17", str(path), "-o", str(executable)],
                check=True,
            )
        start = process_time()
        raw = root_bytes(2 * high)
        assert sha256(raw).hexdigest() == ROOT_DIGEST
        print("Shared root bits, CPU seconds", 2 * high, process_time() - start)
        small, _ = sieve(binary, raw, 2, 1000)
        assert small == small_masks(raw) == {2: 44, 5: 1, 6: 2}
        print("Reduced masks", small)
        remaining, forward_log = sieve(binary, raw, low, high)
        print("Odd exponents and surviving pairs", 2 * (high - low + 1), len(remaining))
        assert not remaining
        check = run([str(reverse)], input=raw, capture_output=True, check=True)
        log = check.stderr.decode()
        reports = forward_log.splitlines()[:-1]
        assert len(reports) == 31
        assert ["reverse " + line for line in reports] == log.splitlines()[:-1]
        for prime, count in ((7, 41951822), (47, 161308), (97, 210), (139, 0)):
            row = f"q={prime} paired heights left={count}\n"
            assert row in forward_log
            print(row.strip())
        print(log.splitlines()[-1])
        print("Parent peak bytes", resource.getrusage(0).ru_maxrss)


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (9, 10))
    ctx.threads = 1
    lookup_checks()
    replay()
