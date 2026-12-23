"""Check the zero-run interval, mixed-window boundaries and exact orders."""

from collections import Counter
from math import gcd, isqrt, lcm


def zero_windows(value, steps):
    width = value.bit_length()
    for i in range(1, width - steps):
        prefix = value >> (width - i)
        if value >> (width - i - steps) == prefix << steps:
            yield i, prefix


def check_center(value, dyadic, margin, retained, full, counts):
    width = value.bit_length()
    size = retained * value << dyadic
    cap = (full - 1).bit_length()
    keep = dyadic // 2 - margin - cap - 1
    assert keep >= 1 and size % full == 0
    leading = set()
    for steps in range(1, 5):
        assert size << steps > (full * full) << (width + 2 * margin + 2)
        failures = 0
        for i, prefix in zero_windows(value, steps):
            counts["zero"] += 1
            trailing = (prefix & -prefix).bit_length() - 1
            common = gcd(prefix, value)
            assert common * common << (trailing + steps) < value
            index = gcd(size, full * common << max(keep, trailing + 1))
            if (index << margin) ** 2 < size + 1:
                continue
            # Square and clear the powers of two in each strict endpoint test.
            assert trailing + 1 > keep
            assert (full << (i + margin + 1)) ** 2 > size
            assert (full << (width - i - steps + margin + dyadic)) ** 2 > size
            start = i - trailing
            assert (full << (width - start - steps + margin + 1)) ** 2 > size
            leading.add(start)
            failures += 1
        counts["failed_margin"] += failures
        penalty = cap if retained == full else 2 * cap
        assert failures <= max(0, 2 * margin + penalty + 2 - steps)
    assert len(leading) <= 1
    counts["single_run"] += bool(leading)


def check_mixed(value, counts):
    width = value.bit_length()
    cutoff = 1 << ((17 * width + 59) // 60)
    prefixes = [value >> (width - i) for i in range(1, width)]
    common = [gcd(e, value) for e in prefixes]
    starts = [i for i, e in enumerate(prefixes) if e % 2]
    ends = [i - 1 for i in starts[1:]] + [len(prefixes) - 1]
    runs = [r for r, (u, v) in enumerate(zip(starts, ends)) for _ in range(u, v + 1)]
    for steps in range(1, 5):
        marked = []
        bad = []
        for i in range(len(prefixes) - steps):
            if runs[i] == runs[i + steps]:
                continue
            counts["mixed"] += 1
            if lcm(*common[i:i + steps + 1]) < cutoff:
                continue
            bad.append(i)
            counts["bad_start"] += common[i] >= cutoff
            if not marked or runs[i] > marked[-1]:
                marked.append(runs[i + steps])
        counts["bad_mixed"] += len(bad)
        assert len(bad) <= 2 * steps * len(marked)
        for i in bad:
            assert any(starts[r] - steps <= i < starts[r]
                       or ends[r] + 1 - steps <= i <= ends[r] for r in marked)


def has_order(x, order, prime, q):
    return pow(x, order, prime) == 1 and all(
        pow(x, order // r, prime) != 1 for r in (2, q) if order % r == 0
    )


def check_orders(level, d, q):
    size = (2 * d) ** level
    prime = size + 1
    assert all(prime % j for j in range(2, isqrt(prime) + 1))
    assert has_order(3, size, prime, q)
    counts = Counter()
    for retained in (1, q):
        value = d ** level // retained
        for steps in range(1, 5):
            for _, prefix in zero_windows(value, steps):
                trailing = (prefix & -prefix).bit_length() - 1
                odd = q * gcd(prefix, value)
                indices = {
                    "full": gcd(size, odd << (trailing + 1)),
                    "lost_bit": gcd(size, odd << max(1, trailing)),
                    "lost_gcd": gcd(size, q << (trailing + 1)),
                }
                for label, index in indices.items():
                    for j in range(1, min(33, size // index)):
                        x = pow(3, prefix + j * index, prime)
                        for offset in range(steps + 1):
                            exponent = prefix << offset
                            original = pow(3, exponent, prime)
                            order = size // gcd(exponent, size)
                            exact = has_order(x, order, prime, q)
                            if label == "full":
                                assert exact and pow(x, order, prime) == 1
                                assert pow(x, size // index, prime) == pow(
                                    original, size // index, prime)
                                counts["states"] += 1
                                counts["different_dyadic"] += (
                                    pow(x, size >> level, prime)
                                    != pow(original, size >> level, prime))
                            else:
                                counts[label] += not exact
                            x = x * x % prime
        # An appended one need not preserve the odd part of the order.
        for i in range(1, value.bit_length() - 1):
            prefix = value >> (value.bit_length() - i)
            following = value >> (value.bit_length() - i - 1)
            if following % 2:
                index = gcd(size, 2 * (prefix & -prefix) * q * gcd(prefix, value))
                order = size // gcd(following, size)
                for j in range(1, min(33, size // index)):
                    x = pow(3, prefix + j * index, prime)
                    counts["mixed_fail"] += not has_order(3 * x * x % prime, order, prime, q)
    return counts


def physical_counts():
    level = 1 << 23
    steps = 2048
    rank = (steps * steps + 3 * steps) // 2
    assert rank == 2_100_224
    assert steps * (steps + 1) < 1 << 23
    assert 2_120_000 - rank - steps - 23 - 4 > 5000
    assert 7210 - 128 - steps - 23 - 4 > 5000
    for margin in (level - 369, 2_120_000, 7210):
        central = 2 * margin + 740 - steps
        assert 2 * level - margin - 370 >= 1
        rows = []
        for shift, packed in enumerate((45, 48, 45, 49, 54, 61, 59), 4):
            eligible = (39 - shift) * level - 369 - steps
            total = central + 2 * steps * packed
            rows.append((total / eligible, shift, total, eligible))
        print("Margin, central, worst fraction / shift / count / denominator",
              margin, central, max(rows))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic assertions")
    physical_counts()
    replay = Counter()
    for odd in range(3, 8192, 2):
        check_mixed(odd, replay)
        for panel in ((10, 2, 1, 1), (12, 1, 1, 3), (12, 1, 3, 3)):
            if odd * panel[2] % panel[3] == 0:
                check_center(odd, *panel, replay)
    assert replay["failed_margin"] and replay["bad_start"]
    print("Integer replay", dict(replay))
    orders = check_orders(2, 343, 7) + check_orders(4, 71, 71)
    assert all(orders[key] for key in ("lost_bit", "lost_gcd", "mixed_fail", "different_dyadic"))
    print("Order replay", dict(orders))
