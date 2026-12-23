"""Transfer one Lucas trace suffix to all prescribed Euler reverse roots."""

import resource
from collections import Counter

from flint import ctx, fmpz
from gmpy2 import jacobi, mpz, powmod


def advance(start, steps, modulus):
    value = start
    for _ in range(steps):
        value = (value * value - 2) % modulus
    return value


def endpoint(p, h, checkpoint):
    """Return the needed trace suffix, or None for a failed checkpoint."""
    modulus = (1 << p) - 1
    root = 1 << ((p + 1) // 2)
    j = min(16, h)
    traces = {j: advance(checkpoint, h - j, modulus)}
    while j > 3:
        value = traces[j]
        j -= 1
        traces[j] = (value * value - 2) % modulus
    return traces if traces[3] in (root, modulus - root) else None


def odd_trace(value, doubled, k, modulus):
    """Return D_k(value) and products used. The last bit of k is always one."""
    if k == 1:
        return value, 0
    low, high = value, doubled
    products = 0
    for digit in bin(k)[3:-1]:
        middle = (low * high - value) % modulus
        if digit == "0":
            low, high = (low * low - 2) % modulus, middle
        else:
            low, high = middle, (high * high - 2) % modulus
        products += 2
    return (low * high - value) % modulus, products + 1


def canonical(p, traces):
    """Prime modulus required. Select the unique square root which is a square."""
    modulus = (1 << p) - 1
    root = 1 << ((p + 1) // 2)
    k = 1 if traces[3] == root else 3
    roots = [root]
    products = 0
    for j in range(4, max(traces) + 1):
        trial, cost = odd_trace(traces[j], traces[j - 1], k, modulus)
        products += cost
        if jacobi(trial, modulus) == -1:
            trial = modulus - trial
            k = (1 << (j - 1)) - k
        roots.append(trial)
    assert products <= (max(traces) - 3) ** 2
    return roots, products


def long_chain(p, h, checkpoint, last_trace):
    """Yield the canonical roots in order, using balanced blocks of sign choices."""
    modulus = (mpz(1) << p) - 1
    root = mpz(1) << ((p + 1) // 2)
    x = mpz(checkpoint)
    flips = bytearray(h + 1)
    calls = 0

    def mul(first, second):
        nonlocal calls
        calls += 1
        a, b = first
        c, d = second
        ac = a * c
        bd = b * d
        return (
            (ac - bd) % modulus,
            ((a + b) * (c + d) - ac - bd + x * (bd % modulus)) % modulus,
        )

    def down(term, count):
        for _ in range(count):
            term = mul(term, term)
        return term

    def visit(lo, hi, prefix, base):
        if lo == hi:
            a, b = prefix
            trial = (2 * a + x * b) % modulus
            if jacobi(trial, modulus) == -1:
                flips[lo] = 1
                trial = modulus - trial
            yield int(trial)
            return
        mid = (lo + hi - 1) // 2
        distance = hi - mid
        yield from visit(lo, mid, down(prefix, distance), down(base, distance))
        for i in range(lo, mid + 1):
            if flips[i]:
                prefix = mul(prefix, base)
            base = mul(base, base)
        yield from visit(mid + 1, hi, prefix, base)

    z = (mpz(0), mpz(1))
    prefix = z if last_trace == root else mul(z, mul(z, z))
    yield int(root)
    yield from visit(4, h, prefix, down(z, 3))
    d = h - 3
    assert calls <= 2 * d * (d - 1).bit_length() + 5


def check_long():
    for p, h in (
        (5, 5),
        (7, 7),
        (13, 13),
        (17, 16),
        (31, 31),
        (61, 61),
        (127, 127),
        (521, 131),
        (607, 607),
    ):
        modulus = (1 << p) - 1
        start = advance(4, p - h, modulus)
        expected = direct(p, h)
        for checkpoint in (start, modulus - start):
            traces = endpoint(p, h, checkpoint)
            assert list(long_chain(p, h, checkpoint, traces[3])) == expected
        print("Long depth and roots per sign", h, len(expected) - 1)
    p = 337223773
    d = p - 3
    products = p - 3 + 8 * d * (d - 1).bit_length() + d + 20
    print("Full chain, direct squares, new scalar products", d * (p - 1), products)


def direct(p, depth):
    modulus = (1 << p) - 1
    roots = [1 << ((p + 1) // 2)]
    for _ in range(4, depth + 1):
        base = roots[-1] + 2
        value = int(powmod(base, 1 << (p - 2), modulus))
        if value * value % modulus != base % modulus:
            return None
        roots.append(value)
    return roots


def check_exponents():
    outcomes = Counter()
    agreements = 0
    for p in range(5, 258, 2):
        if not fmpz(p).is_prime():
            continue
        modulus = (1 << p) - 1
        h = min(p, 16)
        seed = advance(4, p - h, modulus)
        traces = endpoint(p, h, seed)
        expected = bool(fmpz(modulus).is_prime())
        assert (traces is not None) == expected
        roots = direct(p, h)
        outcomes[(expected, roots is not None)] += 1
        if expected:
            recovered, _ = canonical(p, traces)
            assert recovered == roots
            agreements += len(recovered) - 1
    print(
        "Prime and Euler pass", dict(outcomes), "canonical root comparisons", agreements
    )


def check_all_checkpoints():
    p, h = 17, 16
    modulus = (1 << p) - 1
    expected = direct(p, h)
    counts = Counter()
    largest = 0
    for checkpoint in range(modulus):
        traces = endpoint(p, h, checkpoint)
        if traces is None:
            continue
        counts[traces[3]] += 1
        recovered, cost = canonical(p, traces)
        assert recovered == expected
        largest = max(largest, cost)
        # Also test the one-cubic correction when later signs are arbitrary.
        corrected = checkpoint
        if traces[3] != expected[0]:
            corrected = checkpoint * (traces[h - 1] - 1) % modulus
        assert advance(corrected, h - 3, modulus) == expected[0]
    assert sorted(counts.values()) == [1 << (h - 3)] * 2
    print(
        "Order-16-bit trace counts by branch", dict(counts), "maximum products", largest
    )


def check_quarter():
    for p in (127, 521, 607, 1279, 2203):
        h = (p + 3) // 4
        modulus = (mpz(1) << p) - 1
        checkpoint = int(advance(mpz(4), p - h, modulus))
        traces = endpoint(p, h, checkpoint)
        recovered, cost = canonical(p, traces)
        assert recovered == direct(p, 16)
        print("p, suffix squares, extra products", p, h - 3, cost)


def main():
    resource.setrlimit(resource.RLIMIT_CPU, (4, 5))
    ctx.threads = 1
    check_exponents()
    check_all_checkpoints()
    check_quarter()
    check_long()


if __name__ == "__main__":
    main()
