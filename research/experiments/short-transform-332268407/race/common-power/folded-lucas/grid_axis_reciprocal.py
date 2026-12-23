"""Check reciprocal denominators and their blockwise size on the packed axis."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, lcm, prod
from time import process_time

from flint import ctx, fmpz

from grid_axis_packed import DEPTH, OFF, choices, multiplier
from grid_axis_window import records


# Endpoint and exponent widths from grid_axis_packed.py.
LABEL_LOG_FLOOR = 332_192_810
SQUARES = 340_589_466


def mask_pairs(bits):
    """Distinct disjoint masks with the larger mask first."""
    for signs in product((-1, 0, 1), repeat=bits):
        high = sum(1 << i for i, s in enumerate(signs) if s > 0)
        low = sum(1 << i for i, s in enumerate(signs) if s < 0)
        if high > low:
            yield high, low


def comparison_product(off, weights):
    """Exact product of comparison differences with all powers of 2 and 3 removed."""
    result = 1
    for high, low in mask_pairs(len(weights)):
        left = right = 1
        for i, on in enumerate(weights):
            if high >> i & 1:
                left *= on
                right *= off
            if low >> i & 1:
                left *= off
                right *= on
        difference = left**2 - right**2
        assert difference > 0
        for p in (2, 3):
            while difference % p == 0:
                difference //= p
        result *= difference
    return result


def euler_gcd(modulus, exponent):
    return gcd(modulus, pow(3, exponent, modulus) + 1)


def control(depth, off, radix_bits, k, all_subsets=False):
    weights = [int(a) for a in choices(depth, off, radix_bits)]
    size = 1 << depth
    tags = [int(multiplier(j, off, weights)) for j in range(size)]
    q = 1 << k
    c = q * (tags[0] * tags[-1])**2
    labels = [1 + q * t**2 for t in tags]
    assert labels[-1] < q**2 and all(n % 12 == 5 for n in labels)
    assert all(c == (n - 1) * t**2 for n, t in zip(labels, reversed(tags)))
    hits = [i for i, n in enumerate(labels) if fmpz(n).is_prime()]
    comparison = comparison_product(off, weights)
    full = (1 << size) - 1
    subsets = range(1, full + 1) if all_subsets else [full]
    cancellations = multiple = 0
    for mask in subsets:
        chosen = [n for i, n in enumerate(labels) if mask >> i & 1]
        prime_product = prod(labels[i] for i in hits if mask >> i & 1)
        total = sum(Fraction(1, n) for n in chosen)
        whole = prod(chosen)
        common = lcm(*chosen)
        reduced = total.denominator
        assert common % reduced == 0
        assert comparison % (whole // common) == 0
        assert comparison**2 % (whole // reduced) == 0
        assert euler_gcd(reduced, c // 2) == prime_product == euler_gcd(whole, c // 2)
        # Multiply the reduced fraction by W modulo its denominator.
        scaled = total * (pow(3, c // 2, reduced) + 1)
        assert reduced == prime_product * scaled.denominator
        cancellations += common > reduced
        multiple += sum((mask >> i) & 1 for i in hits) > 1

    if radix_bits:
        modulus = 1 << (depth + 1)
        assert (prime_product - 1) // q * pow(tags[0], -2, modulus) % modulus == len(hits)
    if all_subsets:
        assert cancellations and multiple
        print("Nonempty subsets, multiple hits, further cancellations",
              len(subsets), multiple, cancellations)
    print("Depth, off, radix bits, k, prime indices, P/L, L/den(S)",
          depth, off, radix_bits, k, hits, whole // common, common // reduced)

    # Complement moments give an ordinary real series for the full selection.
    partial = Fraction()
    for order in range(1, 7):
        moment = prod(a**(2 * order) + off**(2 * order) for a in weights)
        assert moment == sum(t**(2 * order) for t in tags)
        partial += Fraction((-1)**(order + 1) * moment, c**order)
        error = (-1)**order * (total - partial)
        assert error == sum(Fraction(1, n * (n - 1)**order) for n in labels)
        assert euler_gcd(partial.denominator, c // 2) == 2


def loss(bits):
    """Upper bound on log2(product/lcm) by the highest changed bit."""
    result = 0
    for i in range(bits):
        count = 3**i
        changed = count + 2 * i * count // 3
        high = count * (1 << i) + ((1 << i) - 1) * count // 3
        trailing = (count - 1) // 2
        result += 350 * changed + high - 47 * count - trailing
    return result


def ledger():
    assert OFF == (1 << 175) - 1 and DEPTH == 23
    assert (OFF**(2 * DEPTH)).bit_length() == 8050
    excluded = set(records()[:, 1].tolist())
    survivors = (1 << DEPTH) - len(excluded)
    print("Unresolved positions", survivors)
    for bits in range(1, 9):
        explicit = 0
        for high, low in mask_pairs(bits):
            delta = high - low
            trailing = (delta & -delta).bit_length() - 1
            explicit += 350 * (high | low).bit_count() + high - 47 - trailing
        assert explicit == loss(bits)

    print("b, loss, largest block population, scope, log floor, TB, write years")
    for bits in (11, 16, 17, 18):
        blocks = 1 << (DEPTH - bits)
        missing = Counter(index >> bits for index in excluded)
        members = (1 << bits) - min(missing[block] for block in range(blocks))
        cost = loss(bits)
        widths = {
            "LCM": members * LABEL_LOG_FLOOR - cost,
            "one denominator": members * LABEL_LOG_FLOOR - 2 * cost,
            "sum of widths": survivors * LABEL_LOG_FLOOR - 2 * blocks * cost,
        }
        for scope, width in widths.items():
            years = width * SQUARES / (8 * 320_000_000_000 * 365 * 86400)
            print(bits, cost, members, scope, width, f"{width / 8e12:.6f}", f"{years:.4f}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    control(3, 1, 0, 36, all_subsets=True)
    control(3, 1, 0, 42)
    control(4, 5, 0, 46)
    control(4, 5, 10, 264)
    control(4, 5, 10, 270)
    control(4, 5, 10, 308)
    ledger()
    print("Single-thread CPU seconds after imports", process_time() - start)
