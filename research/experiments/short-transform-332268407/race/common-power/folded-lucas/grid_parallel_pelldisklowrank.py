"""Check the conjugate valuations and forced coefficient orders of the disk basis."""

from time import process_time

from flint import ctx, fmpz

from grid_parallel_pelldisk import RADIUS_BITS
from grid_parallel_pelldisklowlog import direct_masks
from grid_parallel_pelldiskmix import CUTOFF, coefficients, intervals, rank


def gray(i):
    return i ^ (i >> 1)


def orders(h):
    """Orders at all places over t = 0, using the two lifts of each odd root."""
    size = 1 << h
    previous = [[0]]
    for level in range(1, h + 1):
        half = 1 << (level - 1)
        current = []
        for i in range(2 * half):
            mask = gray(i)
            j = min(i, 2 * half - 1 - i)
            row = []
            for k in range(2 * half):
                valuation = 0
                for bit in range(level):
                    if (mask >> bit) & 1:
                        modulus = 8 << bit
                        root = min((2 * k + 1) % modulus, -(2 * k + 1) % modulus)
                        other = modulus // 2 - root
                        valuation += (modulus + other**2 - root**2) // (2 * modulus)
                m = min(k, 2 * half - 1 - k)
                assert valuation == previous[j][m] + (half - k if i >= half else 0)
                minimum = (mask.bit_count() - i) // 2
                assert valuation >= minimum + max(0, i - k)
                if i == k:
                    assert valuation == minimum
                row.append(valuation)
            current.append(row)
        previous = current
    print("Final order matrix size, levels checked", size, h)


def forced(h, cutoff, masks):
    size = 1 << h
    rows = coefficients(h, cutoff)
    scales = (1 << cutoff) - 1
    checked = hits = 0
    distinct = set()
    for k in range(size):
        mask = gray(k)
        assert intervals(mask)[0] == k
        weight = mask.bit_count()
        word = rows[mask]
        if word:
            valuation = (word & -word).bit_length() - 1
            assert size * (2 * valuation + weight) > k * (size - 1 - k)
        quotient, r = divmod(k * (k + 1) // 2, size)
        gap = min(k, size - 1 - k) if 0 < k < size - 1 else size - 1
        if r > gap:
            continue
        index = (k - weight) // 2 - quotient
        mark = (masks[r] & scales).bit_count() % 2
        assert index >= 0 and (word >> index) & 1 == mark
        checked += 1
        if mark:
            assert word and valuation == index
            hits += 1
            distinct.add(index)
    if h == 13:
        actual = rank(rows)
        assert actual >= len(distinct)
        print(
            "Cutoff, forced, hits, distinct orders, rank",
            cutoff,
            checked,
            hits,
            len(distinct),
            actual,
        )
    return checked, hits


def reduced():
    total = hits = 0
    for h in range(1, 14):
        masks = direct_masks(1 << h)
        for cutoff in range(1, (h + 1) // 2 + 1):
            checked, marked = forced(h, cutoff, masks)
            total += checked
            hits += marked
    print("All forced comparisons and marks", total, hits)
    primes = products = 0
    for r, mask in enumerate(masks):
        n = 1 + 8 * r
        if fmpz(n).is_prime():
            assert mask.bit_count() == 1
            primes += 1
        if n > 9 and n % 3 == 0 and fmpz(n // 3).is_prime():
            assert mask.bit_count() == 2 and mask & 1
            products += 1
    print("Prime witnesses and scale-zero product witnesses", primes, products)


def bounds():
    """Check constants without allocating integers of the prize bit length."""
    start = 128
    assert 2 ** (start - 1) > 12 * start * 8 * 10**9
    assert 20_000 * start**2 * (start + 2) ** 2 < 2 ** (start // 2)
    assert (start + 1) ** 8 < 2 * start**8
    h = RADIUS_BITS - 2
    assert h == 166_096_417 and 2 * CUTOFF + 3 == h - 2
    for factor in (80, 4000):
        loss = (factor * h**4).bit_length()
        print("Factor, rank strictly exceeds two to the power", factor, h - loss)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    orders(8)
    reduced()
    bounds()
    print("CPU seconds", process_time() - start)
