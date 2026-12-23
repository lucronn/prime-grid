"""Finite controls for the comparison-prime Frobenius orbit bound."""
from collections import Counter
from math import gcd, isqrt, lcm, prod


def prime(n):
    return n >= 2 and all(n % k for k in range(2, isqrt(n) + 1))


def prime_powers(n):
    """Maximal prime-power parts of the small, known comparison orders."""
    powers = []
    for p in range(2, n + 1):
        if n % p == 0 and prime(p):
            power = p
            while n % (power * p) == 0:
                power *= p
            powers.append(power)
    assert prod(powers) == n
    return powers


def check_commutators():
    panels = roots = marked = 0
    for rotation in (4, 8):
        for order in range(rotation, 65, rotation):
            labels = range(order)
            units = [u for u in range(1, order + 1, rotation) if gcd(u, order) == 1]
            generator = next(u for u in units if gcd(order, u - 1) == rotation)
            inverse = pow(generator, -1, order)
            parts = {d: prime_powers(d) for d in range(1, order + 1) if order % d == 0}
            for cap in (1, 2, 5, 16):
                multiple = lcm(*range(1, cap + 1))
                preserves_sides = all(multiple % p == 0 for p in range(2, order + 1)
                                      if order % p == 0 and prime(p))
                for phase in labels:
                    step = phase * multiple % order
                    h = gcd(order, rotation * step)
                    # Compose the four permutations on the labelled roots.
                    image = []
                    for j in labels:
                        x = (j - step) % order
                        x = inverse * x % order
                        x = (x + step) % order
                        image.append(generator * x % order)
                    reached = {phase}
                    x = image[phase]
                    while x not in reached:
                        reached.add(x)
                        x = image[x]
                    assert x == phase
                    assert reached == set(range(phase % h, order, h))
                    if preserves_sides:
                        assert all(gcd(order, x) == gcd(order, phase) for x in reached)
                        marked += 1
                    # Twisted roots, with the independent CRT coordinates combined.
                    for t in parts[h]:
                        lengths = [t // gcd(t, phase * (1 - u)) for u in units]
                        assert max(lengths) == t // gcd(t, rotation * phase) <= cap
                    matches = {j for j in labels if all((j - phase) % t == 0 for t in parts[h])}
                    assert matches == reached
                    panels += 1
                    roots += order
    print("Phase panels, root images, panels preserving index", panels, roots, marked)


def negative_control():
    p, rotation, order = 257, 4, 32
    assert prime(p) and (p - 1) % order == 0
    endpoint = pow(3, (p - 1) // order, p)
    assert pow(endpoint, order // 2, p) == p - 1
    # Orient the primitive root at this place by the endpoint, giving phase one.
    assert gcd(order, rotation) == 4
    observed = [j for j in range(order) if (j - 1) % order == 0]
    assert observed == [1] and len(observed) < order // rotation
    lengths = {order // gcd(order, 1-v) for v in range(1, order, rotation)}
    assert lengths == {1, 2, 4, 8}
    print("Non-normal root set, endpoint, full orbit lengths", endpoint, sorted(lengths))


def check_sides():
    for degree, bases in ((2, range(2, 41, 2)), (4, range(2, 41, 2)), (2, range(42, 513, 2))):
        count = Counter()
        for base in bases:
            m = base**degree
            p = m + 1
            if base % 3 == 0 or not prime(p):
                continue
            assert pow(3, m // 2, p) == p - 1
            count["primes"] += 1
            value, order = 3, 1
            while value != 1:
                value = value * 3 % p
                order += 1
            index = m // order
            assert m == index * order and index % 2 == 1
            small = [r for r in range(3, base + 1, 2) if base % r == 0 and prime(r)]
            for exponent in (1, 2):
                all_pass = True
                for r in small:
                    w = r**exponent
                    assert m % (2*w) == 0
                    minus = pow(3, m // (2*w), p) == p - 1
                    assert minus == (pow(3, m // w, p) == 1) == (index % w == 0)
                    count["failed" if minus else "passed"] += 1
                    if minus:
                        all_pass = False
                        if base > 40:
                            print("First failed extra side: base, prime, w, index", base, p, w, index)
                            break
                if all_pass:
                    assert prod(small)**(exponent - 1) % index == 0
                elif base > 40:
                    break
            if base > 40 and count["failed"]:
                break
        print("Small primes and complements", degree, bases.start, dict(count))
    # A small prime with negative Euler sign but failed side w = 5.
    assert prime(41) and pow(3, 20, 41) == pow(3, 4, 41) == 40


def top_power(r, cap):
    power = 1
    while power * r <= cap:
        power *= r
    return power


def check_grid():
    rotation = 1 << 22
    probes = 1 << 40
    qmin, qmax = 810_024_961, 1_103_626_241
    assert qmax < 2**31 < 2**40 < qmin**2
    # Any five admissible fields give the same ratio after cancellation.
    fields = []
    for q in range(qmin, qmax + 1, 1 << 19):
        if prime(q):
            fields.append(q)
            if len(fields) == 5:
                break
    assert len(fields) == 5
    core = prod(fields)
    multipliers = [d for d in range(458, 639, 2) if d % 3]
    odd = {d: [r for r in range(5, d // 2 + 1, 2) if d % r == 0 and prime(r)]
           for d in multipliers}
    assert Counter(map(len, odd.values())) == {0: 1, 1: 38, 2: 22}
    for bits in (31, 32, 36, 40):
        cap = 1 << bits
        ratios = {}
        for d, small in odd.items():
            bound = (probes + 1) * rotation * cap
            ratios[d] = bound * prod(top_power(r, cap) // r for r in small)
            # Rebuild W, V and the supported part of the orbit lcm separately.
            side = [next(r**i for i in range(1, 38) if r**i >= 2**37) for r in small]
            w = core**2 * prod(side)
            v = core * prod(x // r for x, r in zip(side, small, strict=True))
            supported = prod(max(r**i for i in range(bits + 1) if r**i <= cap)
                             for r in [2, *small, *fields])
            assert ratios[d] * w == (probes + 1) * rotation * v * supported
        peak = max(ratios.values())
        steps = (peak - 1).bit_length()
        assert 2**(steps-1) < peak <= 2**steps
        assert steps < 180 and 10_000 * steps < 332_192_429
        print("Cap bits, maximum levels, maximizing multipliers",
              bits, steps, [d for d in multipliers if ratios[d] == peak])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the verification")
    check_commutators()
    negative_control()
    check_sides()
    check_grid()
