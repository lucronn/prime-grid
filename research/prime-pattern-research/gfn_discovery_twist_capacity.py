"""Upper bounds on GFN bases under a strict field-word budget."""

from collections import defaultdict
from decimal import Decimal, ROUND_CEILING, localcontext
from itertools import combinations
from math import gcd, isqrt, log2, prod

from gfn_discovery_plane_capacity import target_bits
from gfn_family_eighth_stock import integer_root
from gfn_skip_ten_check import CAPS, N as BINARY_LENGTH
from structure import primes_through, strong_prime_check


LOW = target_bits()
HIGH = 333_192_839
WORDS = 11 * BINARY_LENGTH
CAP = CAPS[0]
FIELDS = 22
MIN_LENGTH = 1_000_000
MAX_SUPPORT = 21
SUPPORTS = [factors for size in (1, 2)
            for factors in combinations(primes_through(MAX_SUPPORT), size)
            if prod(factors) <= MAX_SUPPORT]


def above_power(a, b, exponent, m):
    """Decide a/b > 2**(exponent/m) by integer bracketing, including equality."""
    assert min(a, b, exponent, m) > 0
    for scale in (1, 8, 64, 512, 4096):
        shift, remainder = divmod(scale * exponent, m)
        left = a**scale
        right = b**scale << shift
        if left <= right:
            return False
        if not remainder or left >= 2 * right:
            return True
    raise ArithmeticError("increase guard precision")


def smooth_fits(m, product, support):
    # (9/16)^2 / .99 = 225/704. Strict because log2(N-1) exceeds LOW.
    return above_power(704 * product, 225 * m * support**2, 2 * LOW, m)


def volume():
    assert (LOW, WORDS, CAP) == (332_192_806, 23_068_672, 1_103_626_241)
    assert CAP >= 2**30 and 30 * WORDS > 2 * LOW
    # Decimal.ln is correctly rounded to nearest. Round the quotient up.
    with localcontext() as ctx:
        ctx.prec = 48
        ctx.rounding = ROUND_CEILING
        bits_upper = Decimal(CAP).ln().next_plus() / Decimal(2).ln().next_minus()
        assert 22_116_989 * bits_upper < 2 * LOW
    assert not above_power(CAP**10, 5450, 20 * LOW, WORDS)
    ten_length = (WORDS - 1) // 10
    print("Minimum words, maximum percentage saved", 22_116_990,
          100 * (1 - 22_116_990 / WORDS))
    print("Ten-field length, guard bits, required bits", ten_length,
          10 * log2(CAP) - 2 * LOW / ten_length, log2(5450))

    assert WORDS < LOW and WORDS % FIELDS == 0
    assert not smooth_fits(MIN_LENGTH, CAP**FIELDS, 1)
    length = WORDS // FIELDS
    assert smooth_fits(length, CAP**FIELDS, MAX_SUPPORT)
    assert not smooth_fits(length, CAP**FIELDS, MAX_SUPPORT + 1)
    assert MAX_SUPPORT < 2 * 3 * 5 and len(SUPPORTS) == 13
    print("Maximum relaxed support", MAX_SUPPORT)


def compatible_product(r, s, f, divisors):
    """Maximum odd product using the two published congruences."""
    step = 2 << s
    first = 1 + step * ((-2 * pow(step, -1, r)) % r)
    other = -1 + r * ((2 * pow(r, -1, step)) % step)
    assert first == other % (step * r) and first > 13
    candidates = range(first, CAP + 1, step * r)
    assert all(q % r == r - 1 and q % step == 1 for q in candidates)
    primes = [q for q in candidates if strong_prime_check(q)]
    assert primes == [q for q in candidates if all(q == p or q % p for p in divisors)]
    return prod(primes[-f:])


def admissible_orders():
    """Relax s <= k, then union the possible r over binary lengths."""
    orders = {support: set() for support in SUPPORTS}
    compatible = {support: set() for support in SUPPORTS}
    divisors = primes_through(isqrt(CAP))
    limit = (HIGH + (1 << 19) - 1) >> 19
    checks = banks = 0
    for r in range(1, limit + 1, 2):
        for s in range(WORDS.bit_length()):
            m = r << s
            f = min(FIELDS, (WORDS - 1) // m)
            if m < MIN_LENGTH or not f:
                continue
            assert f * m < WORDS and (f == FIELDS or (f + 1) * m >= WORDS)
            if r == 1:
                assert not smooth_fits(m, CAP**f, 1)
            product = None
            for support in SUPPORTS:
                radical = prod(support)
                fits = smooth_fits(m, CAP**f, radical)
                slack = (f * log2(CAP) - 2 * LOW / m
                         - log2(m * (9/16)**2 * radical**2 / .99))
                assert abs(slack) > 1e-9 and fits == (slack > 0)
                checks += 1
                if fits:
                    orders[support].add(r)
                    if product is None:
                        product = compatible_product(r, s, f, divisors)
                        banks += 1
                    if smooth_fits(m, product, radical):
                        compatible[support].add(r)
                        print("Compatible r, s, m, f, D", r, s, m, f, radical)
    print("Physical guard comparisons", checks)
    print("Odd orders admitting any support", sorted(set.union(*orders.values())))
    print("Banks checked, compatible orders", banks, sorted(set.union(*compatible.values())))
    assert compatible[(2,)] == {255, 511}
    assert not any(rows for support, rows in compatible.items() if support != (2,))
    return orders, compatible


def groups(support, orders, ceiling):
    """Yield (odd order, other prime power, last d). Order zero pools d=1."""
    second = support[1] if len(support) == 2 else None
    if support[0] == 2:
        weight = second or 1
        while weight <= ceiling:
            yield 0, weight, 1
            if second is None:
                break
            weight *= second
    for r in orders:
        weight = second or 1
        for _ in range(1, r):
            if weight << r > ceiling:
                break
            yield r, weight, integer_root(ceiling // weight, r)
            if second is None:
                break
            weight *= second


def count(support, orders, k, low=LOW, high=HIGH):
    power = 1 << k
    ceiling = 1 << ((high + power - 1) // power)
    width = (high - low + power - 1) // power
    total = 0
    for r, _, last in groups(support, orders, ceiling):
        if r == 0:
            total += 1
        elif support[0] == 2:
            total += last - 1
        else:
            total += last // 2
    return total * width


def toy_control(low):
    """Factor the bases directly and check every covered counting group."""
    orders = (3, 5, 7, 9)
    divisors = primes_through(64)
    actual = defaultdict(set)
    shared = pooled = odd = empty = 0
    for base in range(2, 4096, 2):
        if not 1 << low < base**2 < 1 << 24:
            continue
        factors = {}
        rest = base
        for prime in divisors:
            while rest % prime == 0:
                rest //= prime
                factors[prime] = factors.get(prime, 0) + 1
        if rest > 1:
            factors[rest] = 1
        for r in orders:
            d = prod(p**(e // r) for p, e in factors.items())
            support = tuple(p for p, e in factors.items() if e % r)
            if not support:
                assert d >= 2 and base == d**r
                empty += 1
                continue
            if prod(support) > MAX_SUPPORT:
                continue
            assert support in SUPPORTS
            shared += gcd(d, prod(support)) > 1
            pooled += d == 1
            odd += support[0] > 2
            weight = prod(p**(factors[p] % r) for p in support[1:])
            actual[support, r if d > 1 else 0, weight, d].add(base)
    capacity = {}
    for support in SUPPORTS:
        for r, weight, last in groups(support, orders, 4096):
            for d in range(1 if r == 0 else 2, last + 1):
                if support[0] == 2 or d % 2 == 0:
                    capacity[support, r, weight, d] = (24 - low + 1) // 2
    assert sum(capacity.values()) == sum(count(s, orders, 1, low, 24) for s in SUPPORTS)
    assert all(len(bases) <= capacity[key] for key, bases in actual.items())
    print("Toy lower bit, occupied groups, capacity, shared/pooled/odd/empty",
          low, len(actual), sum(capacity.values()), shared, pooled, odd, empty)
    return shared, pooled, odd, empty


def controls():
    checks = 0
    for m in range(1, 16):
        for exponent in range(1, 36):
            for a, b in ((2, 1), (17, 8), (9, 16), (64, 1)):
                direct = a**m > b**m << exponent
                assert above_power(a, b, exponent, m) == direct
                checks += 1
    print("Short exact guard comparisons", checks)
    coverage = [toy_control(low) for low in (20, 23)]
    assert all(sum(column) for column in zip(*coverage))


def ceilings(orders):
    totals = [0, 0]
    print("Support, raw ceilings k>=20 and k>=19")
    for support in SUPPORTS:
        larger = sum(count(support, orders[support], k) for k in range(20, HIGH.bit_length()))
        all_k = larger + count(support, orders[support], 19)
        print(prod(support), larger, all_k)
        totals[0] += larger
        totals[1] += all_k
    print("Raw ceilings", *totals)
    return totals


def main():
    volume()
    controls()
    orders, compatible = admissible_orders()
    totals = ceilings(orders)
    restricted = ceilings(compatible)
    assert all(b <= a for a, b in zip(totals, restricted))
    assert totals == [4_488, 1_317_890]
    assert restricted == [901, 2_713]
    assert totals[1] < min(1_548_532, 1_582_313)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    main()
