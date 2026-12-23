"""Check the two-prime certificate on the Mersenne product family."""

from collections import Counter
from itertools import combinations
from math import gcd, prod

from flint import ctx, fmpz

from grid_inspector_transfer import TARGET, TRIAL_LIMIT, inventory, tree_cost
from grid_knownresidual import exponents


def target_rows():
    indices = [p for p in exponents() if 61 <= p <= 82589933]
    candidates = inventory(indices)
    wheel = prod(r for r in range(2, TRIAL_LIMIT + 1) if fmpz(r).is_prime())
    factors = {p: pow(2, p, wheel) - 1 for p in indices}
    # Keep the modular products small even for the longest row.
    for row in candidates:
        x = 8
        for p in row:
            x = x * factors[p] % wheel
        if gcd(pow(x, 4, wheel) + 1, wheel) == 1:
            yield row


def schedules():
    rows = list(target_rows())
    assert len(rows) == 939
    # A pair with the least exponent sum gives the shortest verifier.
    pairs = [
        min((p + b, p, b) for b, p in combinations(row, 2) if 2 * (p + b) >= TARGET + 5)
        for row in rows
    ]
    largest = [sum(row[-2:]) for row in rows]
    assert min(largest) == 50001534
    assert all(2 * weight >= TARGET + 5 for weight in largest)
    old = [3 * TARGET + 8 + 3 + tree_cost(row) + min(row) for row in rows]
    new = 4 * TARGET + 11
    assert min(old) > new
    print("Largest two sums", min(largest), max(largest))
    print("Smallest sufficient pair sums", min(pairs), max(pairs))
    print(
        "Production bounds",
        4 * (TARGET - max(largest)) + 11,
        4 * (TARGET - min(largest)) + 11,
    )
    print("Old", min(old), max(old), sum(old), "new", new, new * len(rows))
    print("Ratio", sum(old) / (len(rows) * new))
    print("Tight pair example", rows[pairs.index(min(pairs))])


def check(y, b, p, n):
    small = 2**b - 1
    large = 2**p - 1
    a = pow(y, (small * large) ** 3, n)
    if gcd(a, n) != 1:
        return False
    saved = pow(a, 2**b, n)
    high = pow(saved, 2 ** (p - b), n)
    # Clear both divisions in the sign and nonvanishing comparisons.
    return (pow(high, 2**b, n) * a + high * saved) % n == 0 and (high + a) * (
        saved + a
    ) % n != 0


def direct(y, small, large, n):
    exponent = (small * large) ** 4
    return (
        pow(y, exponent, n) == n - 1
        and (pow(y, exponent // small, n) + 1) * (pow(y, exponent // large, n) + 1) % n
        != 0
    )


def reduced():
    counts = Counter()
    for b, p in combinations((5, 7, 13, 17, 19, 31), 2):
        small, large = 2**b - 1, 2**p - 1
        assert fmpz(small).is_prime() and fmpz(large).is_prime()
        for r in range(1, 311, 2):
            if r % 3 == 0 or 8 * r >= small * large:
                continue
            n = 1 + (8 * r * small * large) ** 4
            assert (small * large) ** 8 > n and n % 24 == 17
            prime = bool(fmpz(n).is_prime())
            counts["prime" if prime else "composite"] += 1
            for w in range(1, 17):
                y = pow(3 * w * w, 2048 * r**4, n)
                passed = check(y, b, p, n)
                assert passed == direct(y, small, large, n)
                if passed:
                    assert prime
                    counts[f"seed {w}"] += 1
                    for missing in (small, large):
                        bad = pow(y, missing**4, n)
                        assert pow(bad, (small * large) ** 4, n) == n - 1
                        assert not check(bad, b, p, n)
                        counts["lost components"] += 1
                    break
                if not prime:
                    break
            else:
                raise AssertionError((b, p, r))
    print("Reduced", counts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    ctx.threads = 1
    schedules()
    reduced()
