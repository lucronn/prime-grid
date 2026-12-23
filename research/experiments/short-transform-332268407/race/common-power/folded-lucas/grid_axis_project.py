"""Replay the unrestricted quarter-grid count on small packed-family controls."""
from collections import Counter
from math import isqrt
from time import process_time

from flint import ctx, fmpz


def representatives(side):
    for b in range(side // 2):
        for a in range(1, side // 2 + 1):
            yield a + b * side


def quarter_sum(n):
    side = isqrt(n)
    return sum((81 * pow(x, 4, n) + 1) // n for x in representatives(side))


def audit(n, total):
    """Check the orbit partition and compare with a separate full root count."""
    side = isqrt(n)
    assert side * side + 1 == n and n % 8 == 1
    seen = bytearray(n)
    baseline = 0
    for x in representatives(side):
        rotated = x * side % n
        for member in (x, n - x, rotated, n - rotated):
            assert not seen[member]
            seen[member] = 1
        baseline += 81 * pow(x, 4, n) // n
    assert seen.count(1) == n - 1
    assert baseline % 16 == 0
    roots = sum(pow(x, 4, n) == n - 1 for x in range(n))
    assert 4 * (total - baseline) == roots
    return roots


def three_bins(n):
    """Negative control for deleting the unit restriction in the earlier projection."""
    bins = [0, 0, 0]
    for x in range(n):
        y = pow(x, 4, n)
        for shift in (1, 3, 9, 27):
            bins[(shift * y % n) % 3] += 1
    assert all(count % 4 == 0 for count in bins)
    return tuple((count // 4) % 4 for count in bins)


def controls():
    for k in range(4, 17, 2):
        order = 1 << k
        for b in range(1, isqrt(67_999 // order) + 1, 2):
            if b % 3 == 0:
                continue
            n = 1 + order * b * b
            if not any(n % d == 0 for d in range(order + 1, isqrt(n) + 1, order)):
                yield n


def main():
    labels = list(controls())
    expected = [int(fmpz(n).is_prime()) for n in labels]
    started = process_time()
    totals = [quarter_sum(n) for n in labels]
    elapsed = process_time() - started
    assert [total % 4 for total in totals] == expected
    counts = Counter()
    for n, total, prime in zip(labels, totals, expected, strict=True):
        roots = audit(n, total)
        counts[roots] += 1
        if n in (17, 1937):
            bins = three_bins(n)
            assert bins == (2, 2, 1)
            print("Label, unrestricted bins, quarter residue, prime", n, bins, total % 4, prime)
    assert 0 in counts and 4 in counts and any(roots >= 16 for roots in counts)
    print("Labels, primes, quarter terms", len(labels), sum(expected), sum(n // 4 for n in labels))
    print("Full root counts and frequencies", dict(sorted(counts.items())))
    print("Quarter sums CPU seconds", elapsed)
    first_bits = 332_192_811
    print("Minimum log2 terms per packed label", first_bits - 3)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    started = process_time()
    main()
    print("CPU seconds after imports", process_time() - started)
