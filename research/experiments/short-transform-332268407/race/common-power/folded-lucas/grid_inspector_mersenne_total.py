"""Two fixed parity series and the dyadic split check for odd Mersenne exponents."""

import resource
from math import isqrt
from time import process_time


def sparse(limit, formula):
    bound = isqrt(limit) + 2
    return [e for i in range(-bound, bound + 1) if 0 <= (e := formula(i)) <= limit]


def product(bits, offsets, cap):
    value = 0
    for offset in offsets:
        value ^= bits << offset
    return value & cap


def packed(limit, *factors):
    cap = (1 << (limit + 1)) - 1
    value = 1
    for offsets in factors:
        value = product(value, offsets, cap)
    return value


def total_series(limit):
    # E(q) H_2(q) H_2(q^3)
    return packed(
        limit,
        sparse(limit, lambda i: i * (3 * i - 1) // 2),
        sparse(limit, lambda i: 4 * i * i - i),
        sparse(limit, lambda i: 3 * (4 * i * i - i)),
    )


def unrestricted(limit):
    # E(q)^3 E(q^3)^5 = psi(q) E(q^3) E(q^12).
    return packed(
        limit,
        [i * (i + 1) // 2 for i in range(isqrt(2 * limit) + 1)],
        sparse(limit, lambda i: 3 * i * (3 * i - 1) // 2),
        sparse(limit, lambda i: 6 * i * (3 * i - 1)),
    )


def split_series(limit, j):
    r = 1 << j
    cap = (1 << (limit + 1)) - 1
    value = sum(1 << (r * u * u // 4) for u in range(1, isqrt(4 * limit // r) + 1, 2))
    # H(q)^(-1) = H(q) H(q^2) H(q^4) ... over the binary field.
    support = sparse(limit, lambda i: r * i * i - i)
    while len(support) > 1:
        value = product(value, support, cap)
        support = [2 * t for t in support if 2 * t <= limit]
    return value


def progression(limit, step):
    # Enumerate each pair d<e once by its smaller member. Every unit
    # modulo step=12,24 is self-inverse, so e = 7d mod step.
    out = bytearray(limit + 1)
    for d in range(1, isqrt(step * limit + 7) + 1, 2):
        if d % 3 == 0 or (step == 24 and d % 8 not in (1, 7)):
            continue
        e = d + (6 * d) % step
        assert e > d and d * e % step == 7
        for i in range((d * e - 7) // step, limit + 1, d):
            out[i] ^= 1
    return out


def split_pairs(limit, j):
    # Count positive odd a,b for which (ra+1)(rb-1) = 4r*index - 1.
    r = 1 << j
    out = bytearray(limit + 1)
    for a in range(1, 4 * limit // (r - 1) + 1, 2):
        b = a % 4
        numerator = r * a * b + b - a
        assert numerator % 4 == 0
        for i in range(numerator // 4, limit + 1, r * a + 1):
            out[i] ^= 1
    return out


def unpack(value, limit):
    table = [bytes(x >> i & 1 for i in range(8)) for x in range(256)]
    return b"".join(table[t] for t in value.to_bytes(limit // 8 + 1, "little"))[
        : limit + 1
    ]


def all_checks():
    pmax = 21
    upper = 2 ** (pmax - 2) - 1
    limit = 2**17 - 1
    start = process_time()
    general = unrestricted(upper)
    middle = process_time()
    specific = total_series(limit)
    stop = process_time()
    assert unpack(specific, limit) == progression(limit, 24)
    assert unpack(general, upper)[1::3] == progression((upper - 1) // 3, 12)
    splits = {}
    for j in range(3, (pmax + 1) // 2):
        width = 2**16
        splits[j] = split_series(width, j)
        assert unpack(splits[j], width) == split_pairs(width, j)
    print(
        "Both progression lengths, dyadic comparisons",
        limit + 1,
        (upper - 1) // 3 + 1,
        len(splits) * (width + 1),
    )
    print(
        "Packed CPU ms, unrestricted and restricted",
        round(1000 * (middle - start), 3),
        round(1000 * (stop - middle), 3),
    )
    for p in range(3, pmax + 1, 2):
        n = 2**p - 1
        half = 0
        levels = 0
        for d in range(1, isqrt(n) + 1):
            if n % d:
                continue
            e = n // d
            half += 1
            if d == 1:
                continue
            if d % 8 != 1:
                d, e = e, d
            assert d % 8 == 1 and e % 8 == 7
            low = (d - 1) & -(d - 1)
            assert low == (e + 1) & -(e + 1)
            levels ^= 1 << (low.bit_length() - 1)
        selected = sum(
            (splits[j] >> (1 << (p - j - 2)) & 1) << j for j in range(3, (p + 1) // 2)
        )
        assert selected == levels
        a = specific >> ((n - 7) // 24) & 1
        b = general >> ((n - 3) // 4) & 1
        assert a == b == half % 2 == (1 + selected.bit_count()) % 2
        print(p, half, a, [j for j in splits if levels >> j & 1])


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (5, 6))
    all_checks()
