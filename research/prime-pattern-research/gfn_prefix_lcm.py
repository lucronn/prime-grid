"""Disjoint bad prefix windows and an all-prefix quotient certificate."""

from bisect import bisect_left
from collections import Counter
from fractions import Fraction
from math import gcd, lcm, log2, prod


def components(value):
    """Yield the odd prime powers of a small input."""
    prime = 3
    while prime * prime <= value:
        power = 1
        while value % prime == 0:
            value //= prime
            power *= prime
        if power > 1:
            yield prime, power
        prime += 2
    if value > 1:
        yield value, value


def potential(gap, cap):
    index = -1
    scaled = gap
    while scaled < cap:
        index += 1
        scaled *= 2
    return (1 - index) * gap / 2 - cap / 2 ** (index + 1)


def check_packing(width, cutoff, primes, positions, divisors, packed, counts):
    size = len(packed)
    counts["peak_hits"] = max(counts["peak_hits"], size)
    if not packed:
        return
    joint = 1
    for _, prime_power in primes:
        cap = log2(prime_power)
        peaks = []
        for start, end in packed:
            peaks.append(max((gcd(prime_power, divisors[i]), positions[i])
                             for i in range(start, end + 1)))
        cuts = [0, width]
        mass = 1
        for power, point in sorted(peaks, reverse=True):
            j = bisect_left(cuts, point)
            left, right = point - cuts[j - 1], cuts[j] - point
            assert power < 1 << min(left, right)
            drop = (potential(left + right, cap) - potential(left, cap)
                    - potential(right, cap))
            assert log2(power) <= drop + 1e-9
            cuts.insert(j, point)
            counts["insertions"] += 1
            mass *= power
        joint *= mass
        for h in range(1, 6):
            # Clear the logarithms and denominators in the affine bound.
            scale = 1 << h
            assert mass**scale * prime_power**scale <= (
                (1 << (h * width * scale // 2)) * prime_power ** (size + 1))
            counts["affine_bounds"] += 1
    assert joint >= 1 << (size * cutoff)
    for h in range(1, 6):
        scale = 1 << h
        if size >= scale:
            assert size * cutoff * scale < (
                len(primes) * h * scale // 2 + size + 1 - scale) * width


def check_windows(value, primes, counts, examples):
    width = value.bit_length()
    cutoff = (17 * width + 59) // 60
    threshold = 1 << cutoff
    positions, divisors, runs = [], [], []
    for i in range(1, width):
        prefix = value >> (width - i)
        if prefix % 2:
            positions.append(i)
            divisors.append(gcd(value, prefix))
        runs.append(len(positions) - 1)
        assert divisors[-1] == gcd(value, prefix)
    for steps in (2, 4, 8):
        packed = []
        extra = 0
        for i in range(len(runs) - steps):
            start, end = runs[i], runs[i + steps]
            sublist = divisors[start:end + 1]
            multiple = lcm(*sublist)
            counts["windows"] += 1
            if multiple < threshold:
                continue
            counts["bad"] += 1
            if not packed or start > packed[-1][1]:
                packed.append((start, end))
            if divisors[start] < threshold:
                extra += 1
                if max(sublist) < threshold:
                    counts["all_individual_good"] += 1
                    examples.setdefault(steps, (value, cutoff, i + 1, sublist, multiple))
        counts["extra"] += extra
        assert extra <= 2 * steps * len(packed)
        check_packing(width, cutoff, primes, positions, divisors, packed, counts)


def check_quotients(value, primes, counts, examples):
    for prime, component in primes:
        power = prime
        while power <= component:
            quotient = value // power
            bits = bin(quotient)[2:]
            b = power.bit_length() - 1
            hit = False
            for j in range(1, value.bit_length()):
                divisible = (value >> j) % power == 0
                suffix = quotient % (1 << j)
                assert divisible == (j < len(bits) and 0 < power * suffix < 1 << j)
                counts["cuts"] += 1
                hit |= divisible
            necessary = "0" * b in bits
            sufficient = "0" * (b + 1) in bits
            assert not hit or necessary
            assert not sufficient or hit
            counts["quotients"] += 1
            counts["hits"] += hit
            if necessary and not hit:
                counts["false_alarms"] += 1
                examples.setdefault("false_alarm", (value, power, bits))
            if hit and not sufficient:
                counts["missed_by_longer_run"] += 1
                examples.setdefault("short_hit", (value, power, bits))
            power *= prime


def physical_bounds():
    level = 1 << 23
    distinct = [5, 7, 11, 13, 17, 19, 23, 29, 31, 37]
    for shift in range(4, 11):
        width = (40 - shift) * level
        cutoff = (37 - 2 * shift) * level // 2
        r = max(i for i in range(len(distinct) + 1)
                if prod(distinct[:i]) < 1 << (40 - shift))
        h = 4 if shift == 10 else 3
        scale = 1 << h
        bound = Fraction((r * h * scale // 2 + 1 - scale) * width,
                         scale * cutoff - width)
        limit = max(scale - 1, (bound.numerator - 1) // bound.denominator)
        extra = 2 * 2048 * limit
        assert extra * 1000 < (39 - shift) * level - 369 - 2048
        print("shift, r, h, strict bound, K, extra", shift, r, h, bound, limit, extra)


def first_power(prime, bits):
    power = prime
    while power < 1 << bits:
        power *= prime
    return power


def scaled():
    counts = Counter()
    for core in (35, 11 * 13, 5 * 7 * 11 * 13 * 17 * 19 * 23 * 29 * 31):
        primes = [q for q, _ in components(core)]
        full = prod(first_power(q, 37) for q in primes)
        for level in (128, 256, 512, 1024, 2048):
            for side in (1, full):
                value, rem = divmod(core**level, side)
                assert rem == 0
                strict = bin(value)[2:-1]
                passed = True
                counts["inputs"] += 1
                for q in primes:
                    power = first_power(q, 64)
                    quotient, rem = divmod(value, power)
                    assert rem == 0
                    bits = bin(quotient)[2:]
                    b = power.bit_length() - 1
                    longest = max(map(len, bits.split("1")))
                    counts["max_zero_run"] = max(counts["max_zero_run"], longest)
                    passed &= longest < b
                    counts["quotients"] += 1
                    residue = 0
                    for bit in strict:
                        residue = (2 * residue + (bit == "1")) % power
                        if residue == 0:
                            assert longest >= b
                            counts["hits"] += 1
                    counts["cuts"] += len(strict)
                counts["certified"] += passed
    print("Scaled", dict(counts))


def order_controls():
    counts = Counter()
    for level in (2, 4):
        accepted = 0
        for d in range(5, 500, 2):
            if d % 3 == 0:
                continue
            odd = [q for q, _ in components(d)]
            n = (2 * d)**level
            p = n + 1
            # Full predecessor witness. Passing proves p prime and ord_p(3)=n.
            if pow(3, n, p) != 1 or any(
                    gcd(pow(3, n // q, p) - 1, p) != 1 for q in [2] + odd):
                continue
            H = d**level
            exponents = [H >> j for j in range(H.bit_length() - 1, 0, -1)]
            base = (1 << level) * prod(odd)
            modulus = gcd(n, base * lcm(*exponents))
            if modulus <= base or modulus == n:
                continue
            accepted += 1
            counts["primes"] += 1
            for m in (modulus, base):
                failures = 0
                for index in range(1, min(129, n // m)):
                    x = pow(3, exponents[0] + index * m, p)
                    for j, e in enumerate(exponents):
                        if j:
                            x = (x * x * (3 if e % 2 else 1)) % p
                        original = pow(3, e, p)
                        assert pow(x, n // m, p) == pow(original, n // m, p)
                        order = n // gcd(n, e)
                        exact = (pow(x, order, p) == 1 and all(
                            pow(x, order // q, p) != 1
                            for q in [2] + odd if order % q == 0))
                        failures += not exact
                        counts["states"] += 1
                if m == modulus:
                    assert failures == 0
                else:
                    counts["weaker_failures"] += failures
            if accepted == 2:
                break
        assert accepted == 2
    assert counts["weaker_failures"]
    print("Exact orders", dict(counts))


if __name__ == "__main__":
    physical_bounds()
    counts, examples = Counter(), {}
    for value in range(3, 16386, 2):
        primes = list(components(value))
        check_windows(value, primes, counts, examples)
        check_quotients(value, primes, counts, examples)
    print("Exhaustive", dict(counts))
    print("First examples", examples)
    scaled()
    order_controls()
