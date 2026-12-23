"""Arithmetic certificates isolating the zero coordinate on a Mersenne sphere."""

import resource
from hashlib import sha256
from math import gcd, isqrt
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_inspector_mersenne_sphere import direct_heights
from grid_inspector_prune import prime_list

MIN_P = 332_192_831
LIMIT = 600_000
A = 23_800_000
WITNESSES = [r for r in prime_list(380) if r > 3 and r % 8 in (3, 5)]
SMALL = [q for q in prime_list(LIMIT) if q % 8 in (1, 7)]
BASE_BITS = (
    2 + sum(r.bit_length() for r in WITNESSES) + 2 * sum(q.bit_length() for q in SMALL)
)
CLASSES = (1, 5, 7, 11, 13, 17, 19, 23)


def class_counts(limit):
    """Count primes in each reduced class modulo 24 via floor quotients."""
    root = isqrt(limit)
    large = limit // np.arange(1, limit // (root + 1) + 1, dtype=np.int64)
    xs = np.concatenate((large, np.arange(root, 0, -1, dtype=np.int64)))
    counts = np.array([(xs - r) // 24 + 1 - int(r == 1) for r in CLASSES])
    reverse = xs[::-1]
    for q in prime_list(root):
        if q < 5:
            continue
        end = len(xs) - np.searchsorted(reverse, q * q)
        divided = xs[:end] // q
        index = np.where(divided > root, limit // divided - 1, len(xs) - divided)
        source = [CLASSES.index(q * r % 24) for r in CLASSES]
        counts[:, :end] -= (
            counts[np.ix_(source, index)] - counts[source, len(xs) - q + 1, None]
        )
    return list(map(int, counts[:, 0]))


def witness(p, q, xi):
    """Return a prime r at which q times the residual norm is a nonsquare."""
    for r in WITNESSES:
        n = pow(2, p, r) - xi(r) ** 2
        if pow(q * n, (r - 1) // 2, r) == r - 1:
            return r
    return None


def uniform():
    # A simultaneous character match for two different primes is impossible.
    codes = set()
    for q in SMALL:
        if q % 24 == 7:
            code = tuple(pow(q, (r - 1) // 2, r) for r in WITNESSES)
            assert code not in codes
            codes.add(code)
    short = [r for r in WITNESSES if 1620 % (r - 1) == 0]
    for q in (7, 31, 79, 103):
        for j in range(1620):
            if gcd(j, 1620) == 1:
                assert any(
                    pow(q * (pow(2, j, r) - 1), (r - 1) // 2, r) == r - 1 for r in short
                )
    # Round the product upwards after every multiplication.
    scale = 1 << 80
    product = scale
    for q in SMALL:
        if q != 127:
            product = (product * (q * q - 2 * q + 2) + q * q - 1) // (q * q)
    left = (4 * A * product) // (3 * scale)
    assert left == 5_425_994
    # Check that (A+1)*4m-1 exceeds the sphere radius using scaled integers.
    assert (1023 * (A + 1) - 1) ** 2 > 2**69
    size = BASE_BITS + 29 * left
    assert size + (left + 2).bit_length() < MIN_P // 2 - 36
    print(
        "witness primes, signatures, survivors, CRT bits",
        len(WITNESSES),
        len(codes),
        left,
        size,
    )
    for n in (100, 1024, 131071):
        primes = prime_list(n)
        assert class_counts(n) == [sum(q % 24 == r for q in primes) for r in CLASSES]
    lo = class_counts(1 << 25)
    hi = class_counts(1 << 29)
    supply = sum(hi[i] - lo[i] for i in (5, 7))
    assert supply == 6_532_771 and supply > left
    print("17 and 23 mod 24, through 2^25 and 2^29", lo[5::2], hi[5::2], supply)


def square_root(p, q):
    return (int(fmpz(2).sqrtmod(q)) * pow(2, p // 2, q)) % q


def seed(p, bound, primes):
    """Use m = 1 at 3 and all q², m = 0 at the witness primes."""
    live = bytearray([1]) * (2 * bound + 1)
    live[bound] = 0
    start = (bound + 2) % 3
    live[start::3] = bytes(len(range(start, len(live), 3)))
    for q in primes:
        if q % 24 == 7:
            assert witness(p, q, lambda r: 1)
        qq = q * q
        root = square_root(p, q)
        target = pow(2, p, qq)
        root += q * ((target - root * root) // q * pow(2 * root, -1, q) % q)
        assert root * root % qq == target
        for sign in (-1, 1):
            index = (bound + (sign * root - 1) * pow(4, -1, qq)) % qq
            first = index % q
            # Skip q² multiples, including any masked at an earlier prime.
            saved = live[index::qq]
            live[first::q] = bytes(len(range(first, len(live), q)))
            live[index::qq] = saved
    return live


def measured():
    live = seed(MIN_P, A, SMALL)
    digest = sha256(live).hexdigest()
    assert live.count(1) == 5_339_957
    assert digest == "eedbce2cce1838f1eb41a539a04c3fa16f5bece818c7a3e8e69fa445d8399429"
    print(
        "fixed base bits, survivors, total bits, mask",
        BASE_BITS,
        live.count(1),
        BASE_BITS + 29 * live.count(1),
        digest,
    )


def excluded(p, x, n, q):
    return (
        n % q == 0
        and n % (q * q) != 0
        and (q % 24 != 7 or witness(p, q, lambda r: x % r))
    )


def short_crt():
    p = 1279
    bound = 12
    primes = [q for q in SMALL if q <= 31]
    live = seed(p, bound, primes)
    slots = [j - bound for j, x in enumerate(live) if x]
    supply = [q for q in prime_list(1000) if q > 380 and q % 24 in (17, 23)]
    assigned = dict(zip(slots, supply))
    assert len(assigned) == len(slots)
    conditions = [(1, 3)] + [(0, r) for r in WITNESSES] + [(1, q * q) for q in primes]
    for t, q in assigned.items():
        conditions.append(((square_root(p, q) - 1) * pow(4 * t, -1, q) % q, q))
    m = 0
    step = 1
    for residue, mod in conditions:
        m += step * ((residue - m) * pow(step, -1, mod) % mod)
        step *= mod
    upper = 1 << (p // 2 - 5)
    lower = upper * 1023 // 1024
    m += step * ((lower - m + step - 1) // step)
    assert m + len(slots) * step < upper
    for i in range(len(slots) + 1):
        choice = m + i * step
        if all(
            ((1 << p) - (1 + 4 * choice * t) ** 2) % (q * q)
            for t, q in assigned.items()
        ):
            break
    assert lower <= choice < upper and (4 * choice * (bound + 1) - 1) ** 2 > 1 << p
    for t in range(-bound, bound + 1):
        x = 1 + 4 * choice * t
        if t == 0 or x % 3 == 0:
            continue
        n = (1 << p) - x * x
        assert n > 0 or abs(t) == bound

        if t in assigned:
            assert excluded(p, x, n, assigned[t])
        else:
            assert any(excluded(p, x, n, q) for q in primes)
    print(
        "small CRT survivors, product bits, offset, modulus",
        slots,
        step.bit_length(),
        i,
        hex(choice),
    )


def direct(p, d, f):
    """Verify the modulus f times 2^(k−1−d) by direct modular arithmetic."""
    h = p // 2 + 1 - d
    bound = isqrt((1 << (2 * d - 1)) // (f * f))
    assert (
        h > 2 * d + 2 and (bound * f) ** 2 < 1 << (2 * d - 1) < ((bound + 1) * f) ** 2
    )
    live = {t for t in range(-bound, bound + 1) if t and (1 + pow(2, h, 3) * f * t) % 3}
    proofs = {}
    for q in SMALL:
        qq = q * q
        power = pow(2, p, qq)
        step = f * pow(2, h, qq) % qq
        for t in list(live):
            n = (power - (1 + t * step) ** 2) % qq
            if n == 0 or n % q:
                continue
            w = 0
            if q % 24 == 7:
                w = witness(p, q, lambda r, t=t: (1 + t * f * pow(2, h, r)) % r)
                if w is None:
                    continue
            proofs[t] = (q, w)
            live.remove(t)
        if not live:
            break
    assert not live
    print(
        "p, d, f, radius, q certificates, largest q",
        p,
        d,
        f,
        bound,
        len(proofs),
        max(q for q, w in proofs.values()),
    )


def small_walk():
    # Compare directly with the independent signed ternary walk.
    passed = failed = 0
    primes = [q for q in SMALL if q <= 131]
    for k, xs in direct_heights(14):
        p = 2 * k + 1
        for m in range(1, min(48, 1 << (k - 1))):
            radius = isqrt(1 << p)
            bound = (radius + 1) // (4 * m)
            admitted = True
            for t in range(-bound, bound + 1):
                x = 1 + 4 * m * t
                n = (1 << p) - x * x
                if t == 0 or n <= 0 or x % 3 == 0:
                    continue
                if not any(excluded(p, x, n, q) for q in primes):
                    admitted = False
                    break
            same = (sum((x - 1) % (4 * m) == 0 for x in xs) - xs.count(1)) % 2 == 0
            if admitted:
                assert same
                passed += 1
            elif not same:
                failed += 1
    assert passed and failed
    print(
        "small walk, certified projections, differing unprotected projections",
        passed,
        failed,
    )


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (5, 6))
    ctx.threads = 1
    start = process_time()
    small_walk()
    short_crt()
    for p, d, f in [
        (332192831, 2, 1),
        (332237683, 1, 1),
        (332239423, 4, 1),
        (334424399, 2, 1),
        (332192831, 20, 27763),
        (332237683, 20, 26191),
        (334424399, 20, 37251),
    ]:
        direct(p, d, f)
    uniform()
    measured()
    print("CPU seconds", process_time() - start)
