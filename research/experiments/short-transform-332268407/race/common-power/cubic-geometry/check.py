"""Check the forced continued-fraction states of sqrt(X^2-X+1)."""

from decimal import Decimal, localcontext
import json


def advance(x, n, p, q):
    a = (p + x - 1) // q
    p = a * q - p
    q, remainder = divmod(n - p * p, q)
    assert not remainder
    return a, p, q


def check_prefix(ell, u):
    x = 3**ell * u
    n = x * x - x + 1
    p, q = x - 1, x
    for step in range(ell + (u > 1)):
        assert (p, q) == (x - 1, x // 3**step)
        d, h = q, x // q
        # Exact product of complete quotients, (a + b sqrt(n)) / denominator.
        a, b, denominator = 1, 0, 1
        for digit in (2 * h - 1, 1, 2 * d // 3 - 1):
            a, b, denominator = a * p + b * n, a + b * p, denominator * q
            actual, p, q = advance(x, n, p, q)
            assert actual == digit
        assert 3 * a == denominator * (2 * x - 1) and 3 * b == 2 * denominator
    if u == 1:
        assert (p, q) == (x - 1, 1)
        assert advance(x, n, p, q) == (2 * x - 2, x - 1, x)
    else:
        c = (2 * u) % 3
        assert p == x - 1 - c * h
        assert 3 * q == u + 2 * c * (x - 1) - c * c * h


def floor_sum(count, modulus, slope, intercept):
    """Sum floor((slope*i + intercept)/modulus) over 0 <= i < count."""
    total = 0
    while True:
        quotient, slope = divmod(slope, modulus)
        total += quotient * count * (count - 1) // 2
        quotient, intercept = divmod(intercept, modulus)
        total += quotient * count
        if slope * count + intercept < modulus:
            return total
        count, intercept = divmod(slope * count + intercept, modulus)
        slope, modulus = modulus, slope


def period_bound(ell, h, v, stride):
    # Count Q = 3^i (v^stride)^j <= X. Bound log_3(v^stride) on both sides.
    height = h // stride
    with localcontext() as ctx:
        ctx.prec = 60
        numerator = Decimal(v).ln()
        denominator = Decimal(3).ln()
        low = (numerator.next_minus() / denominator.next_plus()).next_minus()
        high = (numerator.next_plus() / denominator.next_minus()).next_plus()

    def grid(left, right):
        a, b = left.as_integer_ratio()
        c, d = right.as_integer_ratio()
        a *= stride
        c *= stride
        max_i = ell + height * a // b
        tail = ell * d // c
        max_j = height + tail
        interior = ell * max_j + floor_sum(height, b, a, 0) + floor_sum(tail, d, -c, -c)
        return 1 + 2 * (max_i + max_j) + 4 * interior

    states = grid(low, high)
    assert states == grid(high, low)
    successors = (ell + 1) * (height + 1) - 1
    mixed = ((ell - 1) * (height - 1) + 1) // 2
    return dict(signed_states=states, extra_successors=successors,
                extra_mixed=mixed, period_lower_bound=states + successors + mixed)


def predicted_states(ell, height, base):
    """Directly enumerate signed roots and extra successors on small inputs."""
    x = 3**ell * base**height
    n = x * x - x + 1
    grid, extras = set(), set()
    a = 1
    while a <= x:
        b = 1
        while a * b <= x:
            q = a * b
            roots = []
            for p in range(x - q, x):
                if (n - p * p) % q:
                    continue
                if b > 1 and p % base not in (1, base - 1):
                    continue
                roots.append(p)
                grid.add((p, q))
            assert len(roots) == (1 + (a > 1)) * (1 + (b > 1))
            if x % q == 0 and q > 1 and a <= 3**ell and b <= base**height:
                extras.add(advance(x, n, x - 1, q)[1:])
                if 1 < a < 3**ell and 1 < b < base**height and q * q <= x:
                    mixed = [p for p in roots if p not in (x - 1, x + 1 - q)]
                    assert len(mixed) == 2
                    outside = advance(x, n, max(mixed), q)[1:]
                    assert outside[1] > x
                    extras.add(outside)
            b *= base
        a *= 3
    assert not grid.intersection(extras)
    return grid | extras


def controls():
    prefixes = 0
    for ell in range(1, 19):
        for u in range(1, 200, 2):
            if u % 3:
                check_prefix(ell, u)
                prefixes += 1

    # A single X can have multiple v^h descriptions. Count distinct X only.
    cases = {}
    for ell in range(2, 12, 2):
        for h in (2, 4, 8):
            for v in range(5, 107, 2):
                x = 3**ell * v**h
                if x > 100_000:
                    break
                if v % 3:
                    cases[x] = ell, h, v
    primes = rejections = short_periods = 0
    examples = []
    for x, (ell, h, v) in sorted(cases.items()):
        n = x * x - x + 1
        prime = all(n % d for d in range(3, x, 2))
        primes += prime
        p, q = x - 1, x
        period = 0
        seen = set()
        while True:
            seen.add((p, q))
            period += 1
            _, p, q = advance(x, n, p, q)
            if (p, q) == (x - 1, x):
                break
        for stride in (h, 1):
            predicted = predicted_states(ell, h // stride, v**stride)
            bound = period_bound(ell, h, v, stride)["period_lower_bound"]
            assert len(predicted) == bound
            missing = len(predicted - seen)
            if stride == h or prime:
                assert not missing and period >= bound
        rejections += bool(missing)
        short_periods += period < bound
        if x in (1521, 2025, 3249, 50625):
            examples.append(dict(x=x, n=n, prime=prime, period=period,
                                 prime_bound=bound, missing_states=missing))
    return dict(prefixes=prefixes, distinct_cycles=len(cases), primes=primes,
                composite_rejections_by_missing_state=rejections,
                composite_rejections_by_length=short_periods, examples=examples)


def target(w):
    v = w
    d = 2**19
    h, ell = 2 * d, 149 * d
    while v % 3 == 0:
        v //= 3
        ell += h
    return dict(w=w, v=v, h=h, ell=ell, forced_prefix=3 * ell + 3,
                unconditional=period_bound(ell, h, v, h),
                if_prime=period_bound(ell, h, v, 1))


if __name__ == "__main__":
    print(json.dumps(dict(controls=controls(), first_survivor=target(1374619003989)), indent=2))
