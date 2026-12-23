"""Evaluate one quarter of the shifted disk's x period using finite-field chirps."""

from time import process_time

import numpy as np
from flint import ctx, fq_default_ctx, fq_default_poly_ctx

from grid_parallel_pellproject import word


def chirp(base, order, quadratic, linear, constant, start, count):
    """Stream base^(quadratic*t² + linear*t + constant) from t=start."""
    value = base ** ((quadratic * start**2 + linear * start + constant) % order)
    ratio = base ** ((quadratic * (2 * start + 1) + linear) % order)
    step = base ** (2 * quadratic % order)
    for _ in range(count):
        yield value
        value *= ratio
        ratio *= step


def quarter(field, bits=14):
    """Three weighted sums by a mod 2^bits for 0 < x < 15P*2^(bits+1)."""
    degree = field.degree()
    assert degree % 2 and 2 <= bits <= degree - 3
    order = 2**degree - 1
    size = 1 << (bits + 3)
    block = (order + 1) // size
    width = size // 4
    stride = 15 * size
    quadratic = stride**2 // 240
    cross = quadratic * block
    blocks = size + 2 * width - 1
    poly = fq_default_poly_ctx(field)
    result = np.empty((1 << bits, 3), dtype=np.uint64)

    # Pair opposite classes mod 15 by counting signed x in just classes 1 and 4.
    # For r=epsilon+15s and x=r+stride*n, x=epsilon+stride*(n+s*block) mod P.
    for column, exponent in enumerate((1, 3, 5)):
        base = field.gen() ** exponent
        sums = [field.zero()] * (1 << bits)
        kernel = poly(list(chirp(base, order, -cross, 0, 0, 1 - width - block, blocks + block - 1)))
        for epsilon in (1, 4):
            constant = (epsilon**2 - 1) * pow(240, -1, order) % order
            linear = 2 * epsilon * stride // 240
            # For t=i*block+h, split the cross term using 2ih=i²+h²−(i−h)².
            inner = chirp(base, order, quadratic + cross, linear, constant, 0, block)
            product = poly(list(inner)) * kernel
            outer = chirp(
                base, order, quadratic * block**2 + cross, linear * block, 0, -width, blocks
            )
            prefix = [field.zero()]
            for i, scale in enumerate(outer):
                prefix.append(prefix[-1] + scale * product[i + block - 1])
            # The nominal interval |x| < stride*width*block exceeds the actual
            # quarter by stride/4 on each side. Drop the two possible edge terms.
            for s in range(size):
                r = epsilon + 15 * s
                if r * r % 16 != 1:
                    continue
                total = prefix[s + 2 * width] + prefix[s]
                if s < width:
                    t = (s - width) * block
                    total += base ** ((constant + linear * t + quadratic * t * t) % order)
                elif s >= size - width:
                    t = (s + width) * block - 1
                    total += base ** ((constant + linear * t + quadratic * t * t) % order)
                bucket = (r * r - 1) // 240 % (1 << bits)
                sums[bucket] += total
        result[:, column] = [word(v) for v in sums]
    # Reflection in this segment pairs equal weights at equal residues mod 2^(bits−2).
    assert not np.any(np.bitwise_xor.reduce(result.reshape(4, -1, 3), axis=0))
    return result


def controls():
    for degree, bits in ((7, 3), (9, 5), (11, 6)):
        field = fq_default_ctx(2, degree, "a")
        order = (1 << degree) - 1
        alpha = field.gen()
        weights = np.array(
            [[word(alpha ** (i * j)) for j in (1, 3, 5)] for i in range(order)], dtype=np.uint64
        )
        actual = quarter(field, bits)
        expected = np.zeros_like(actual)
        for x in range(1, 15 * order * (1 << (bits + 1)), 2):
            if x * x % 240 == 1:
                a = (x * x - 1) // 240
                expected[a % (1 << bits)] ^= weights[a % order]
        assert np.array_equal(expected, actual)
        print("Quarter matched direct enumeration, degree and bucket bits", degree, bits)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions to check the quarter sums")
    ctx.threads = 1
    controls()
    start = process_time()
    table = quarter(fq_default_ctx(2, 33, "a"))
    print("Quarter, first row and CPU seconds", table[0], process_time() - start)
