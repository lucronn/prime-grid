"""Two sparse level-three filters for the total Mersenne parity."""

import resource
from math import isqrt

from flint import arb, ctx, nmod_poly

from grid_inspector_mersenne_bins import inverse_table, read_channel
from grid_inspector_mersenne_total import progression, unpack, unrestricted


def indices(cap, scale):
    index = 0
    while scale * index < cap:
        yield scale * index
        index = 4 * index + 1


def indicator(size, powers):
    coefficients = [0] * size
    for power in powers:
        coefficients[power] = 1
    return nmod_poly(coefficients, 2)


def check_products():
    size = 24 * 4096
    root = isqrt(size - 1)
    delta = indicator(size, (i * i for i in range(1, root + 1, 2)))
    z = indicator(size, [0] + [i * i for i in range(1, root + 1) if i % 3])
    a = indicator(size, (i * i for i in range(1, root + 1, 2) if i % 3))
    assert a == z + z.pow_trunc(4, size)
    assert delta == a.mul_low(z.pow_trunc(8, size), size)
    u = nmod_poly([1], 2)
    for j in list(indices(size, 1))[1:]:
        u += delta.pow_trunc(j, size)
    assert u == delta.mul_low(u.pow_trunc(4, size), size) + 1
    assert u.mul_low(z.pow_trunc(3, size), size) == 1
    seven = a.pow_trunc(7, size)
    original = unpack(unrestricted(size // 4 - 1), size // 4 - 1)
    assert [int(seven[i]) for i in range(7, size, 24)] == list(original[1::6])
    assert sum(original[1::2]) == sum(original[1::6])
    for scale in (1, 2):
        product = delta.pow_trunc(7, size).mul_low(u.pow_trunc(8 * scale, size), size)
        extra = product + seven
        assert extra == seven.mul_low((z + 1).pow_trunc(56 - 24 * scale, size), size)
        assert all(i % 24 == 15 for i, bit in enumerate(extra) if bit)
        print(
            "Scale, progression, hits, extra terms",
            scale,
            size // 24,
            sum(original[1::6]),
            sum(int(x) for x in extra),
        )


def endpoint_checks():
    size = 1 << 20
    table = inverse_table(size)
    for p in range(3, 24, 2):
        m = 2**p - 1
        n = 2 ** (p - 3)
        direct = sum(m % d == 0 for d in range(1, isqrt(m) + 1)) % 2
        if p >= 5:
            assert not table[n - 1]
        for scale in (1, 2):
            taps = list(indices(n, scale))
            assert len(taps) == (p - 1) // 2
            assert sum(int(table[n - 1 - i]) for i in taps) % 2 == direct
    # Keep the final composition for the larger family h*2^p-1.
    max_h = 127
    reference = progression((8 * size - 8) // 12, 12)
    tests = hits = 0
    for p in range(3, 17):
        stop = max_h << (p - 3)
        rows = []
        for scale in (1, 2):
            powers = [7 + 8 * i for i in indices(stop, scale)]
            rows.append(read_channel(table, powers, p, max_h))
        for h in range(1, max_h + 1):
            candidate = (h << p) - 1
            if candidate % 24 != 7:
                continue
            value = reference[(candidate - 7) // 12]
            assert rows[0][h] == rows[1][h] == value
            tests += 1
            hits += value
    print("Odd endpoints, dilated queries, ones", 11, tests, hits)


def projected_power(i):
    """Keep only Y-powers divisible by three in (1+Y)^7 Delta(Y)^i."""
    bits = 1 << i
    for weight, exponent in ((3, i), (1, 7 + 8 * i)):
        while exponent:
            if exponent % 2:
                bits ^= bits << weight
            weight *= 2
            exponent //= 2
    projected = bits & (((1 << (12 * i + 9)) - 1) // 7)
    assert projected.bit_length() == 12 * i + 7
    return projected


def short_support_checks():
    # For these lengths, asking for fewer terms allows at most three
    # additional powers after the mandatory power at i=0.
    for r in range(1, 5):
        size = 4**r
        mask = (1 << size) - 1
        rows = [projected_power(i) & mask for i in range(size)]
        target = 1 ^ rows[0]
        assert target
        extra = r - 1
        sums = {0}
        if extra >= 1:
            sums.update(rows[1:])
        assert target not in sums
        if extra >= 2:
            assert all(target ^ row not in sums for row in rows[1:])
        if extra >= 3:
            assert all(
                target ^ x ^ y not in sums
                for i, x in enumerate(rows[1:], 1)
                for y in rows[i + 1 :]
            )
        for scale in (1, 2):
            residual = 1
            for i in indices(size, scale):
                residual ^= rows[i]
            assert not residual
        print("Length and exact minimum support", size, r + 1)
    p = 332_192_831
    log_threshold = (
        (p - 3) * arb(2).log() + ((11 - 5 * arb(2) ** (3 - p)) / 6).log()
    ) / arb(12).log()
    assert 92_662_846 < log_threshold < 92_662_847
    print("Support bounds", 92_662_847, (p - 1) // 2)


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (5, 6))
    ctx.threads = 1
    ctx.prec = 128
    check_products()
    endpoint_checks()
    short_support_checks()
