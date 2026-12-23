"""Mersenne witness test using signed rotations and a shorter exponent."""

from collections import Counter, deque
from decimal import Decimal
from math import gcd, prod

from mersenne_ll_endpoint import TARGET, minimum_weight, prime_exponent
from mersenne_miller_depth import lucas_lehmer, primes_through, shifted_miller


def rotation_test(a, p, modulus):
    if gcd(a, modulus) != 1:
        return False
    exponent = (modulus - 1) // (2 * p)
    residue = pow(a, exponent, modulus)
    return residue.bit_count() in (1, p - 1)


def exhaust_bases():
    for p in (3, 5, 7, 11, 13):
        modulus = (1 << p) - 1
        factors = (23, 89) if p == 11 else (modulus,)
        assert prod(factors) == modulus and all(prime_exponent(q) for q in factors)
        d = (modulus - 1) // 2
        assert d % p == 0 and d % (p * p) != 0
        targets = {sign * (1 << i) % modulus for i in range(p) for sign in (-1, 1)}
        assert len(targets) == 2 * p
        counts = Counter()
        for a in range(modulus):
            ordinary = pow(a, d, modulus) in (1, modulus - 1)
            image = pow(a, d // p, modulus)
            passed = rotation_test(a, p, modulus)
            assert passed == (image in targets)
            assert not passed or ordinary
            if gcd(a, modulus) != 1:
                assert not ordinary
                counts["nonunit"] += 1
            if ordinary and not passed and not counts["removed"]:
                print("First separation p, base, Miller, quotient", p, a, pow(a, d, modulus), image)
            counts["removed"] += ordinary and not passed
            counts["ordinary"] += ordinary
            counts["rotations"] += passed
        expected = 2 * prod(gcd(d, q - 1) for q in factors)
        assert counts["ordinary"] == expected
        assert counts["rotations"] * p ** (len(factors) - 1) == expected
        assert counts["nonunit"] == modulus - prod(q - 1 for q in factors)
        assert pow(modulus - 1, d // p, modulus).bit_count() == p - 1
        print("Exhaustive", p, dict(counts))
        if p == 11:
            # Doubling the quotient exponent can erase a mixed sign.
            a = next(x for x in range(2, modulus - 1) if x * x % modulus == 1)
            assert not shifted_miller(a, p, modulus)[0]
            assert not rotation_test(a, p, modulus)
            assert pow(a, 2 * (d // p), modulus) == 1
            print("Double-exponent false pass", a)


def compare_banks():
    counts = Counter()
    for p in primes_through(127):
        if p == 2:
            continue
        modulus = (1 << p) - 1
        prime = lucas_lehmer(p, modulus) == 0
        bound = min(modulus - 2, int(2 * Decimal(modulus).ln() ** 2))
        first_miller = first_rotation = None
        for a in primes_through(bound):
            ordinary, _ = shifted_miller(a, p, modulus)
            passed = rotation_test(a, p, modulus)
            assert not prime or passed
            assert not passed or ordinary
            if ordinary and not passed:
                print("Removed prime-base pass", p, a)
            counts["bases"] += 1
            counts["removed"] += ordinary and not passed
            if not ordinary and first_miller is None:
                first_miller = a
            if not passed and first_rotation is None:
                first_rotation = a
        counts["earlier"] += first_miller != first_rotation
        counts["extra candidates"] += first_miller is None and first_rotation is not None
        counts["primes" if prime else "composites"] += 1
    print("Prime bases", dict(counts))


def cyclic_weight(x, length):
    modulus = (1 << length) - 1
    mask = (3 * x % modulus) ^ x
    rotated = (mask << 1 & modulus) | (mask >> (length - 1))
    assert (mask & rotated) == 0
    return mask.bit_count()


def check_paths():
    tested = damaged = 0
    for length in range(2, 14):
        modulus = (1 << length) - 1
        moves = [sign << i for i in range(length) for sign in (1, -1)]
        queue = deque([0])
        distance = {0: 0}
        while queue:
            x = queue.popleft()
            for move in moves:
                y = (x + move) % modulus
                if y not in distance:
                    distance[y] = distance[x] + 1
                    queue.append(y)
        assert len(distance) == modulus
        for x in range(modulus):
            assert cyclic_weight(x, length) == distance[x]
            damaged += ((3 * x & modulus) ^ x).bit_count() != distance[x]
            tested += 1
    assert damaged > 0
    print("Shortest paths and broken wraps", tested, damaged)


def interval_count(p):
    return 2 * (p // 3 - p // 6)


def check_periods():
    checked = matched = exceptions = 0
    for p in primes_through(127):
        if p < 5:
            continue
        length = p - 1
        order = next(i for i in range(1, p) if pow(2, i, p) == 1)
        complete = order == length or (2 * order == length and order % 2 == 1)
        modulus = (1 << length) - 1
        for t in range(1, p + 1):
            x = t * (modulus // p) % modulus
            weight = cyclic_weight(x, length)
            assert weight == minimum_weight(x, length)
            if t == p:
                assert weight == 0
            elif complete:
                assert weight == interval_count(p)
                matched += 1
            else:
                exceptions += weight != interval_count(p)
            checked += 1
    assert exceptions > 0
    print("Carry checks, qualifying multipliers, exceptions outside scope", checked, matched, exceptions)


def stream_fraction(p, numerator, length):
    """Count ordinary digits and differences a block at a time, most significant first."""
    left, right = numerator, 3 * numerator % p
    weight = different = 0
    while length:
        width = min(length, 1 << 17)
        a, left = divmod(left << width, p)
        b, right = divmod(right << width, p)
        weight += a.bit_count()
        different += (a ^ b).bit_count()
        length -= width
    assert (left, right) == (numerator, 3 * numerator % p)
    return weight, different


def target():
    p = TARGET
    length = p - 1
    order = length // 2
    factors = (7, 11, 11, 11, 131, 137)
    assert prime_exponent(p) and all(prime_exponent(q) for q in factors)
    assert prod(factors) == order and order % 2 == 1
    assert pow(2, order, p) == 1 and all(pow(2, order // q, p) != 1 for q in factors)
    assert pow(2, length, p * p) != 1
    weight = interval_count(p)
    positive, negative = [stream_fraction(p, a, order) for a in (1, p - 1)]
    assert positive[0] + negative[0] == order
    assert 2 * positive[1] == 2 * negative[1] == weight
    print("Target order and minimum circular signed weight", order, weight)
    print("Binary weights of two cosets", 2 * positive[0], 2 * negative[0])

    # D lies strictly between 2^(L-29) and 2^(L-28).
    assert (1 << 28) < p < (1 << 29) - 1 and length > 29
    depth = length - 28
    squares = depth - 1
    # D > (1 - 2^-32) 2^L / p. Show D*weight > 2^(p-5 + 2.13).
    assert ((2**32 - 1) * weight)**100 * 2**187 > (2**32 * p)**100
    # log2(4/3) > 83/200, so D * weight^log2(4/3) > 2^(p-19).
    assert 4**200 > 3**200 * 2**83
    assert ((2**32 - 1) * 2**18)**200 * weight**83 > (2**32 * p)**200
    assert weight > 2**26 and 2 * min(positive[0], negative[0]) > 2**27
    print("Depth, fused squares, positive and signed work floors", depth, squares, p - 4, p - 18)
    print("Signed extra multiplications, optimistic break-even per injection",
          weight - 1, (length - squares) / (weight - 1))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    exhaust_bases()
    compare_banks()
    check_paths()
    check_periods()
    target()
