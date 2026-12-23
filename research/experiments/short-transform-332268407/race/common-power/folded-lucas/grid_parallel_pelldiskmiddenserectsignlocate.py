"""Coordinate-free prime indicators from short gaps between nonunits."""

from hashlib import sha256
from math import gcd, prod

from flint import arb, ctx, fmpz


def inputs():
    for k in range(2, 11):
        for c in range(1, 65, 2):
            if c * c + c >= 2**k:
                continue
            x = c << k
            if x > 1024 or x % 3 == 2:
                continue
            yield x * x - x + 1


def scan(n, m):
    # Scan one half for the three-site parity and the whole cycle for the moment.
    last = 0
    gaps = 0
    half = 0
    count = 0
    for a in range(1, n + 1):
        if gcd(a, n) == 1:
            continue
        distance = a - last
        last = a
        if distance <= m:
            gaps += m + 1 - distance
        if distance == 2:
            count += 1
            if a - 1 <= n // 2:
                half += 1
    assert half * 2 == count and gaps % m == 0
    h = n - gaps // m
    return half, h, count


def reduced():
    m = 6
    labels = list(inputs())
    prime_mask = 0
    parity_mask = (1 << len(labels)) - 1
    weighted = total = 0
    counts = []
    for i, n in enumerate(labels):
        p = bool(fmpz(n).is_prime())
        assert gcd(n, m) == 1
        half, h, count = scan(n, m)
        prime_mask |= int(p) << i
        parity_mask ^= (half % 2) << i
        ids = fmpz(n).factor()
        assert all(r % m == 1 for r, e in ids)

        def units(r, factors=ids):
            return prod(int(q) ** (e - 1) * (int(q) - r) for q, e in factors)

        assert h == ((m + 1) * units(1) - units(m + 1)) // m
        assert count == units(1) - 2 * units(2) + units(3)
        hit = pow(h * pow(n, -1, m * m), 2, m * m)
        assert hit == int(p)
        total += hit
        weighted += (i + 1) * hit
        counts.append(count)
    total %= m * m
    weighted %= m * m
    assert parity_mask == prime_mask and total == prime_mask.bit_count()
    assert weighted == sum(i + 1 for i in range(len(labels)) if prime_mask >> i & 1) % (
        m * m
    )
    assert (
        len(labels) == 13 and total == 4 and weighted == 20 and sum(labels) == 2535961
    )
    print(
        "Labels, count, weighted sum, mask",
        len(labels),
        total,
        weighted,
        bin(parity_mask),
    )
    print("Cyclic gap counts", counts)
    print("Full scan positions", sum(labels))
    for n in (13, 1047553):
        ids = fmpz(n).factor()
        print(
            n,
            ids,
            [
                prod(int(q) ** (e - 1) * (int(q) - r) for q, e in ids) % 4
                for r in range(4)
            ],
        )


def full():
    from grid_parallel_pelldiskmiddenserectsign import MASK, M

    ctx.prec = 96
    raw = MASK.read_bytes()
    assert (
        sha256(raw).hexdigest()
        == "b91904402307ce3e250b42dfc2973064056744caf1ce4cc540fa3f0274f7339f"
    )
    labels = int.from_bytes(raw, "little").bit_count()
    assert labels == 4734622 and labels < M * M
    max_count = 337906080 // 40
    bound = 1 / arb(2**40) + (1 + arb(M) * (max_count - 1) / 2**40).log() / M
    print("Mask bytes, moment modulus", (labels + 7) // 8, M * M)
    print("Per-gap bound", bound**2, "All gaps bound", M * bound**2)
    assert bound**2 < arb("2.456e-12") and M * bound**2 < arb("4.126e-6")
    assert labels > 2**22
    print("Lower bound exponent for half-scan", 332242919 + 22 - 1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    full()
    reduced()
