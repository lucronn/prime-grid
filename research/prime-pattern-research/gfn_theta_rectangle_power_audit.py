"""Independent regulator, lift and CRT checks for ordinary powers."""

from bisect import bisect_right
from collections import defaultdict
from fractions import Fraction
from itertools import count
from math import isqrt


L = 2**22
D_MIN = 409237 * 96509
D_MAX = 444557 * 104803


def prime(n):
    return n >= 2 and all(n % t for t in range(2, isqrt(n) + 1))


def regulator():
    log2_low, log2_high = Fraction(693, 1000), Fraction(694, 1000)
    log3, log5, log_ratio = (Fraction(u, 1000) for u in (1099, 1610, 2015))
    l49 = 49 * log2_high / 4 + 3 * log3 / 4 + Fraction(1, 38)
    l50 = (50 * log2_high + 2 * log_ratio + log3 + log5 / 2) / 6 + Fraction(4, 171)
    for bits, bound, ceiling in ((49, l49, 161_000_000), (50, l50, 165_000_000)):
        height = (isqrt(1 << bits) + 1) * bound / (2 * log2_low)
        assert height < ceiling < 166_096_400
        print("Regulator bits below", bits, int(height) + 1)
    assert 3 * (44 * L // 2) > 166_596_349
    checks = 0
    for a in range(2, 1025, 2):
        # Odd terms of a norm-minus-one unit obey the trace recurrence.
        first, third = a, 4 * a**3 + 3 * a
        if a == 4:
            assert third == 268 and third**2 + 1 == 17 * 65**2
        for _ in range(16):
            assert third > first and (third & -third) == (a & -a)
            first, third = third, (4 * a * a + 2) * third - first
            checks += 1
    print("Odd-power controls", checks)


def key(k, p):
    assert k % p
    return pow(k, L, p), (pow(k, p - 1, p * p) - 1) // p


def prefix(p, center, direction):
    classes = defaultdict(set)
    required = (p - 1) // L
    ready = 0
    for step in range(1, 1025):
        k = center + direction * step
        if k <= 0:
            break
        if not k % p:
            continue
        residue, quotient = key(k, p)
        lifts = classes[residue]
        if len(lifts) < 2:
            lifts.add(quotient)
            if len(lifts) == 2:
                ready += 1
                if ready == required:
                    return step
    return None


def prefixes():
    p = 167_772_161
    assert prime(p) and p - 1 == 40 * L
    expected = {1: (194, 265), 30: (252, 208), 31: (164, 241),
                32: (227, 200), 33: (187, 267), 44: (181, None)}
    complete, sufficient = 0, []
    for exponent in range(1, 45):
        center = 1 << (44 - exponent)
        pair = tuple(prefix(p, center, d) for d in (1, -1))
        complete += sum(n is not None for n in pair)
        if exponent in expected:
            assert pair == expected[exponent]
        if None not in pair and 2 * D_MAX * max(pair) <= center * (D_MAX - D_MIN):
            sufficient.append(exponent)
    assert complete == 80 and max(sufficient) == 32
    print("Original complete directions, largest sufficient", complete, max(sufficient))


def windows():
    assert 75_497_473 % 401 == 0
    p = 167_772_161
    assert all(not prime(1 + i * L) for i in range(2, 40, 2))
    for exponent in range(32, 37):
        center = 1 << (44 - exponent)
        others = center * (D_MAX - D_MIN) // D_MAX - 1
        keys = {j: key(center + j, p) for j in range(-others, others + 1) if j}
        failed = 0
        for left in range(others + 1):
            classes = defaultdict(set)
            for j in range(-left, others - left + 1):
                if j:
                    residue, quotient = keys[j]
                    classes[residue].add(quotient)
            if len(classes) != 40 or min(map(len, classes.values())) < 2:
                failed += 1
        print("Exponent, window positions, failures", exponent, others + 1, failed)
        assert failed == (0, 48, 155, 77, 38)[exponent - 32]


def crt():
    cases = 0
    for power in (4, 8):
        for residue in range(0, 18, 2):
            k, modulus = residue, 18
            r = 2 if residue % 3 else 1
            strikes = []
            for d in (1, 5, 7, 11, 13, 17):
                p = next(t for t in count(1 + 2 * power, 2 * power)
                         if t % 3 == 3 - r and (modulus * d) % t and prime(t))
                k += modulus * next(i for i in range(p)
                                    if pow((k + modulus * i) * d, power, p) == p - 1)
                modulus *= p
                double = [i for i in range(p)
                          if pow((k + i * modulus) * d, power, p * p) == p * p - 1]
                assert len(double) == 1
                if double == [0]:
                    k += modulus
                modulus *= p
                strikes.append((d, p))
            assert k % 18 == residue
            for step in (0, 1, 7):
                for d, p in strikes:
                    value = ((k + step * modulus) * d)**power + 1
                    cofactor, rem = divmod(value, p)
                    assert not rem and cofactor % p and cofactor % 3 == 2
                    assert isqrt(cofactor)**2 != cofactor
                    cases += 1
    print("CRT simple strikes checked", cases)


def physical(stride):
    center = 1 << (44 - stride)
    xs = [x for x in range(409237, 444558, 2) if prime(x)]
    ys = [y for y in range(96509, 104804, 2) if y % 3]
    assert len(xs) == len(ys) == 2766
    rows = dict.fromkeys(xs, (1 << len(ys)) - 1)
    samples = [(x, j) for x in xs[::241] for j in range(0, len(ys), 553)]
    primes = [n for n in range(2 * L + 1, 1 << 32, 2 * L) if prime(n)]
    assert len(primes) == 44
    direct_witnesses = 0
    for p in primes:
        modulus = p * p
        hits, doubles = defaultdict(int), defaultdict(int)
        for j, y in enumerate(ys):
            value = pow(y, L, modulus)
            hits[value % p] |= 1 << j
            doubles[value] |= 1 << j
        offsets = []
        for direction in (1, -1):
            seen = set()
            for distance in count(1):
                m = center + direction * distance
                if not D_MIN * center <= D_MAX * m or D_MIN * m > D_MAX * center:
                    break
                inverse = -pow(m << stride, -L, modulus) % modulus
                if inverse % p in seen:
                    continue
                seen.add(inverse % p)
                edge = D_MAX * center if direction > 0 else D_MIN * center - 1
                offsets.append((inverse, edge // m, direction, m))
        checked = False
        for x, alive in list(rows.items()):
            xi = pow(x, -L, modulus)
            for inverse, edge, direction, m in offsets:
                target = xi * inverse % modulus
                selected = alive & hits[target % p]
                if not selected:
                    continue
                limit = bisect_right(ys, edge // x)
                selected &= (1 << limit) - 1 if direction > 0 else -1 << limit
                selected &= ~doubles.get(target, 0)
                if selected:
                    if not checked:
                        d = x * ys[selected.bit_length() - 1]
                        assert m != center and D_MIN * center <= d * m <= D_MAX * center
                        value = pow(d * m << stride, L, modulus) + 1
                        assert value % p == 0 and value != modulus
                        direct_witnesses += 1
                        checked = True
                    alive ^= selected
                    if not alive:
                        break
            if alive:
                rows[x] = alive
            else:
                del rows[x]
        for x, j in samples.copy():
            d = x * ys[j]
            struck = any((value := pow(d * m << stride, L, modulus) + 1) % p == 0
                         and value != modulus for _, _, _, m in offsets
                         if D_MIN * center <= d * m <= D_MAX * center)
            assert struck == (rows.get(x, 0) & (1 << j) == 0)
            if struck:
                samples.remove((x, j))
        remaining = sum(mask.bit_count() for mask in rows.values())
        print("Modulus, remaining", p, remaining)
        if not remaining:
            break
    print("First witness checks", direct_witnesses)
    assert not rows and not samples and p == 1_711_276_033


if __name__ == "__main__":
    regulator()
    prefixes()
    windows()
    crt()
    physical(34)
