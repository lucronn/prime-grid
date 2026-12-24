"""Test a cached reset in the same 17-field layout as the ternary proof step."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd, prod
from random import Random

from flint import ctx

from gfn_discovery_direct_gain import mont
from gfn_discovery_trit_coset import (
    DRAW, EXTRA, FIXED, N, R, RIGHT, SMALL, T, VARIABLE, carry, first, second,
)
from gfn_discovery_trit_coset_pool import JOBS, MAX_BITS, MIN_BITS
from gfn_discovery_trit_coset_price import LOG, WIDTHS, chain, price, switches
from gfn_discovery_trit_narrow_price import binary, group
from gfn_discovery_trits import BLOCK, encode
from gfn_discovery_trits_check import evaluate, multiply
from gfn_discovery_trits_price import root_of_order
from gfn_dither import center


def scale_obstruction(base, fields):
    """Check Jacobi(S/P) by reciprocity without building P."""
    assert base % 2 == 0 and N == 1 << 21
    signs = [center(pow(pow(base, N, q) + 1, (q - 1) // 2, q), q) for q in fields]
    assert prod(signs) == -1 and signs[:5] == [1] * 5
    for width in (BLOCK, 2 * BLOCK):
        order = 3**width - 1
        assert order & -order <= 2 * N
    print("Jacobi factors in seven extra fields", signs[5:])


def prepare(base, s):
    """Check both production block lengths with scalar arithmetic on a short ring."""
    modulus = base**2 + 1
    inverse = pow(s, -1, modulus)
    cache = s % modulus
    for i in range(1, 2 * BLOCK + 1):
        cache = pow(cache, 3, modulus) * inverse % modulus
        if i in (BLOCK, 2 * BLOCK):
            correction = pow(s, (3**i - 1) // 2, modulus)
            assert cache == s * correction % modulus
            assert correction != 1 and s % modulus != 1


def connected(base, fields, length, raw, rng, counts):
    """Run chained short blocks, retaining native input pairs for the field checks."""
    s = prod(fields)
    modulus = base**length + 1
    assert gcd(modulus, s * T) == 1
    inverse = pow(s, -1, modulus)

    def step(terms, a):
        draws = [2 * rng.randrange(DRAW) + 1 for _ in terms]
        return carry(terms, base, fields, a, draws, counts, raw)

    reference = pow(3, rng.randrange(1, 4096), modulus)
    x = encode(reference, base, length)
    examples = {}
    for width in (3, 7):
        cache = encode(s % modulus, base, length)
        assert sum(v != 0 for v in cache) <= 3
        for _ in range(width):
            cache = step(multiply(multiply(cache, cache), cache), 1)
            counts["preparation"] += 1
        correction = pow(s, (3**width - 1) // 2, modulus)
        assert evaluate(cache, base, modulus) == s * correction % modulus
        words = product(range(3), repeat=3) if width == 3 else ((2,) * 7, (0,) * 7)
        for word in words:
            exponent = 0
            for trit in word:
                x = step(multiply(multiply(x, x), x), 3**trit)
                exponent = 3 * exponent + trit
                counts["cubes"] += 1
            reference = pow(reference, 3**width, modulus) * pow(3, exponent, modulus) % modulus
            before = evaluate(x, base, modulus)
            assert before * correction % modulus == reference
            assert before != reference and before * correction * inverse % modulus != reference
            if width == 3:
                examples[3**word[-1]] = x, cache
            reset = multiply(x, cache)
            assert max(map(abs, reset)) <= length * base**2
            x = step(reset, 1)
            assert evaluate(x, base, modulus) == reference
            counts["resets"] += 1
    return examples


def twisted(x, y, beta, q):
    """Product modulo X^D-beta. Keep the two choices of each cache word centered."""
    width = len(x)
    straight = [center(v, q) for v in y]
    wrapped = [center(beta * v, q) for v in y]
    sums = []
    for i in range(width):
        # Negative indices select the wrapped word at i-j+width.
        total = sum(v * (straight if j <= i else wrapped)[i - j] for j, v in enumerate(x))
        assert abs(total) < 2**63
        sums.append(total)
    return sums


def terminal(x, y, base, s, q, beta, m, previous, sigma):
    """Use one Montgomery finish on the product with a scaled, cached second operand."""
    width = len(x)
    if q in RIGHT:
        part = T // q
        left = [center(v * pow(previous * part, -1, q), q) for v in x]
        stored = [v * pow(part, -1, q) % q for v in y]
        weight = R**2 * part * pow(m * s, -1, q)
        cache = [v * weight % q for v in stored]
        result = [mont(v, q) * previous % q for v in twisted(left, cache, beta, q)]
        if previous != 1:
            assert any((previous - 1) * z % q for z in result)
        assert any((part - 1) * z % q for z in result)
        return result

    # The cached operand absorbs (B-X)^(-1). Input weights B^i change the twist.
    delta = base if q in EXTRA else 1
    scale = [pow(delta, i, q) for i in range(width)]
    left = [center(v * w * sigma, q) for v, w in zip(x, scale, strict=True)]
    stored = [center(v * w * sigma, q) for v, w in zip(y, scale, strict=True)]
    twist = beta * pow(delta, -width, q) % q
    geometric = [center(pow(base, width - 1 - i, q) * w, q) for i, w in enumerate(scale)]
    denominator = m * (s // q) * sigma**2 * (pow(base, width, q) - beta)
    weight = R * pow(denominator, -1, q)
    cache = [v * weight % q for v in twisted(stored, geometric, twist, q)]
    products = twisted(left, cache, twist, q)
    return [mont(v, q) * pow(w, -1, q) % q for v, w in zip(products, scale, strict=True)]


def check_field(output, c, base, s, q, beta):
    if q in RIGHT:
        assert all((z * s * (T // q) - R * v) % q == 0
                   for z, v in zip(output, c, strict=True))
    else:
        shifted = [beta * output[-1], *output[:-1]]
        assert all(((base * z - last) * (s // q) - v) % q == 0
                   for z, last, v in zip(output, shifted, c, strict=True))


def transforms(base, fields, examples, counts):
    """Test each admissible physical root sign and interpolate actual short reset pairs."""
    s = prod(fields)
    for q in fields + RIGHT:
        for width, _, _ in WIDTHS:
            if (q - 1) % (2 * N // width):
                continue
            assert width * (q // 2)**2 < 2**63
            sigma = 1
            if q in VARIABLE and q % 3 == 2:
                sigma = pow(R**2 * pow((N // width) * (s // q), -1, q), pow(3, -1, q - 1), q)
            for previous in ((1, 3, 9) if q in RIGHT else (1,)):
                x, y = examples[4 * width][previous]
                root = root_of_order(q, 2 * N // width)
                for beta in (root, -root):
                    left, right = x[:width], y[:width]
                    answer = terminal(left, right, base, s, q, beta, N // width, previous, sigma)
                    exact = twisted([center(v, q) for v in left], right, beta, q)
                    check_field([v * (N // width) for v in answer], exact, base, s, q, beta)
                    counts["physical"] += 1

                omega = root_of_order(q, 8)
                result = [0] * len(x)
                for j in range(4):
                    beta = pow(omega, 2 * j + 1, q)
                    left = [evaluate(x[i::width], beta, q) for i in range(width)]
                    right = [evaluate(y[i::width], beta, q) for i in range(width)]
                    row = terminal(left, right, base, s, q, beta, 4, previous, sigma)
                    for i in range(len(x)):
                        result[i] += row[i % width] * pow(beta, -(i // width), q)
                check_field(result, multiply(x, y), base, s, q, -1)
                counts["interpolations"] += 1
                counts["field outputs"] += len(result)


def budgets(plans):
    # As in the quota replay, log2(3) lies strictly between these rational endpoints.
    upper = LOG + F(1, 10**17)
    credit = F(1_606_193, JOBS)
    cache_charge = 2
    for plan in plans:
        _, blocks, squares, products = chain(plan)
        prefix = squares - ((3**BLOCK - 1) // 2).bit_length() + 1
        old = squares + 2 * products
        native = prefix + int(upper * BLOCK) + 1 + 2 * blocks + cache_charge
        assert native < old
        print("Fixture, blocks, old and native overhead", plan.d, blocks, old, native)

    for width in (BLOCK, BLOCK * 2):
        minimum = int(MIN_BITS / upper) // width
        maximum = int((MAX_BITS + 1) / LOG) // width
        setup = int(upper * width) + 1
        overhead = 3 + setup + 2 * maximum + cache_charge
        assert maximum * (width + 1) + width <= 100 * (N + 683)
        margins = []
        for w in switches():
            binary_step = binary(w)[1]
            transform = 5 * max(price(q, w) for q in VARIABLE)
            transform += sum(price(q, w) for q in FIXED + SMALL)
            carry_cost = 54 + 11 * w + group(6, 12, w) + group(12, 6, w)
            gap = LOG * binary_step - (transform + carry_cost + 9)
            assert gap > 0
            allowance = minimum * width * (gap + credit) / binary_step - overhead
            margins.append((allowance, w))
        floor, price_point = min(margins)
        assert floor > 0 and price_point == F(12, 11)
        print("Block, min/max count, setup, overhead, minimum allowance, per block, price",
              width, minimum, maximum, setup, overhead, float(floor), float(floor / maximum),
              price_point)
    print("Cache bytes, one and two copies", 17 * N * 4, 17 * N * 8)


def main():
    ctx.prec = 256
    rng = Random(20261223221)
    plans = (first(), second())
    counts = Counter()
    for plan in plans:
        base = plan.radix
        fields = tuple(q for q in VARIABLE if base % q == 0) + EXTRA
        s = prod(fields)
        assert len(fields) == 12 and s < base**3 // 4
        scale_obstruction(base, fields)
        prepare(base, s)
        for raw in (False, True):
            examples = {n: connected(base, fields, n, raw, rng, counts) for n in (2, 8, 16, 32)}
            if raw:
                transforms(base, fields, examples, counts)
    assert counts["resets"] == 464 and counts["physical"] == 254
    assert counts["interpolations"] == 127 and counts["field outputs"] == 2664
    print("Connected", dict(counts))
    budgets(plans)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable integer checks")
    main()
