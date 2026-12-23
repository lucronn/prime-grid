"""Contract the zero-key response at all dyadic borrow scales through 4T."""

from functools import cache
from time import process_time

from flint import ctx

from proth_diffusion_bands import monomials, radix_rows
from proth_diffusion_boundary import transpose
from proth_diffusion_compose import apply
from proth_diffusion_lowzero import machine
from proth_diffusion_mixedrank import raw_powers


def fifth_group():
    row = radix_rows(2048)
    heights = raw_powers()
    pairs = []
    for u in range(112):
        for ell in range(1, (113-u)//2):
            value = sum((row(u) >> (32*h-ell)) & 1 for h in heights)
            if value % 2:
                pairs.append((u, ell))
    row.cache_clear()
    assert pairs == [(109, 1)]
    print("Fifth-split pair below 28N", pairs)


def terminal():
    matrices, initial, goal = machine(True)
    reverse = [transpose(m) for m in matrices]
    column = goal
    for bit in (1, 1, 0):  # Top of 28N-e is six.
        column = apply(column, reverse[2*bit])
    fixed = column
    for _ in range(11):
        fixed = apply(fixed, reverse[2])
    assert fixed.bit_count() == 5
    assert not apply(fixed, reverse[2]) and apply(fixed, reverse[3]) == fixed

    # In units of 2^(p/2-10), the total digit weight is below 64.
    candidates = [(0, 0, column)]
    for place in reversed(range(10)):
        following = []
        for prefix, used, current in candidates:
            for digit in range(4):
                weight = used+((digit+int(digit == 2)) << place)
                if weight >= 64:
                    continue
                middle = apply(current, reverse[2+(digit >> 1)])
                end = apply(middle, reverse[2+(digit & 1)])
                if end:
                    following.append((4*prefix+digit, weight, end))
        candidates = following
    assert candidates == [(511, 61, fixed)]
    print("Sole twenty-bit prefix, forced weight", candidates[0][:2])

    def response(e, d):
        length = (e-1).bit_length()
        assert 1 <= d <= 1 << length
        v = fixed
        for k in reversed(range(length)):
            i, j = (-e >> k) & 1, (-d >> k) & 1
            v = apply(v, reverse[2*i+j])
        return (v & initial).bit_count() % 2

    return response


def residual():
    response = terminal()
    # The bound excludes j=6,7 and hence all larger j by steps of two.
    for j in (6, 7):
        assert 3*(1 << ((j+1)//2)) <= 1 << (j-1)
    for scale in (32, 64):
        row = radix_rows(2*scale**2)
        live = []
        pairs = 0
        for e in range(1, 25):
            costs = row(4*scale-e)
            for d in range(1, (1 << (e-1).bit_length())+1):
                if (costs >> (2*scale**2-d)) & 1:
                    pairs += 1
                    if response(e, d):
                        live.append((e, d))
        row.cache_clear()
        assert pairs == 10 and live == [(3, 1)]
        print("Scale, odd residuals, surviving gaps", scale, pairs, live)


def polynomials(width):
    """Append one low digit to each shorter path, retaining every cost."""
    rows = [1]+[0]*(width-1)
    for u in range(width//2):
        fourth = int('000'.join(bin(rows[u])[2:]), 2)
        for digit in range(int(u == 0), width-2*u):
            x = 2*u+digit
            if not digit & ~(2*x+1):
                rows[x] ^= fourth << digit
    return rows


def controls():
    # Separate algebraic low-input extension on actual paths.
    matrices, initial, goal = machine(False)
    reverse = [transpose(m) for m in matrices]
    split = 5

    @cache
    def low(x, delta):
        v = initial
        for i in range(split):
            v = apply(v, matrices[2*((x >> i) & 1)+((delta >> i) & 1)])
        return v

    @cache
    def high(x, delta):
        if not x and not delta:
            return goal
        parent = high(x >> 1, delta >> 1)
        return apply(parent, reverse[2*(x & 1)+(delta & 1)])

    expected = (6, 21, 54, 137, 424, 1480)
    rows = polynomials(256)
    count = 0
    for exponent, beyond in enumerate(expected):
        t = 1 << exponent
        n = 1024*t*t
        for j in range(1, exponent+4):
            w = 1 << j
            hits = []
            for y, costs in enumerate(rows[:w]):
                x = 28*n-w+y
                for delta in monomials(costs):
                    left = low(x % 32, delta % 32)
                    right = high(x >> split, delta >> split)
                    count += 1
                    if (left & right).bit_count() % 2:
                        hits.append((w-y, delta))
            if w < 4*t:
                assert not hits
            elif w == 4*t:
                assert hits == [(3, 2*t*t-1)]
            else:
                assert len(hits) == beyond
        high.cache_clear()
    assert count == 140_984
    print("Controls through T=32, hits at next scale", count, expected)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    fifth_group()
    residual()
    controls()
    print("CPU seconds", round(process_time()-start, 4))

