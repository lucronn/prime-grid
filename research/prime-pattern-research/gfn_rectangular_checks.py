"""Bounded-error mixed power checks and their terminal correction for GFN jobs."""

from collections import Counter, defaultdict
from decimal import Decimal as D, ROUND_CEILING, ROUND_FLOOR
from itertools import combinations, product
from math import gcd, isqrt, lcm, prod
from random import Random

from gfn_bases import YEAR
from gfn_checks import SPAN, lengths
from gfn_coded_rows import RATES
from gfn_discovery import MIXED, PLAIN, cap, interval
from gfn_retry_pool import seconds
from structure import primes_through


RADIX = 16
RUN = 51
INTERIORS, REMAINDER = divmod(SPAN - 1, MIXED)
FIRST = REMAINDER + 1
TRANSITIONS = INTERIORS + 1
LIMIT_BITS = 46
MAX_EXTRA = 9 * LIMIT_BITS


def directions(count, radix):
    return [(1 + 2 * (j % radix), 1 << (j // radix)) for j in reversed(range(count))]


def direct_exponents(weights, block):
    return [(right << block) - left for left, right in zip(weights, weights[1:])]


def direct(values, weights, first, block, chunks, modulus):
    seed = pow(values[0], weights[0] << first, modulus)
    correction = sum(w * c for w, c in zip(weights, chunks, strict=True))
    result = seed * pow(3, correction, modulus) % modulus
    powers = direct_exponents(weights, block)
    assert weights[-1] == 1 and min(powers) > 0
    for sample, exponent in zip(values[1:], powers, strict=True):
        result = result * pow(sample, exponent, modulus) % modulus
    return result


class Arithmetic:
    """Count wide operations. A missing accumulator is initialized by copying."""

    def __init__(self, modulus):
        self.modulus = modulus
        self.squares = 0
        self.products = 0

    def multiply(self, left, right):
        if left is None:
            return right
        self.products += 1
        return left * right % self.modulus

    def square(self, value, amount=1, triple=False):
        self.squares += amount
        result = pow(value, 1 << amount, self.modulus)
        return 3 * result % self.modulus if triple else result

    def finish(self, acc, block, low, run, factors, correction):
        """Use a clean run of ones, then scan the seed, correction and low factors."""
        cached = acc
        width = 1
        for bit in bin(run)[3:]:
            cached = self.multiply(self.square(cached, width), cached)
            width *= 2
            if bit == "1":
                cached = self.multiply(self.square(cached), acc)
                width += 1
        assert width == run
        copies, tail = divmod(block - low, run)
        assert copies
        for j in range(1, copies + 1):
            factors[block - j * run].append(cached)
        for bit in range(low, low + tail):
            factors[bit].append(acc)
        top = max(max(factors), correction.bit_length() - 1)
        result = None
        for bit in range(top, -1, -1):
            triple = (correction >> bit) & 1
            if bit == top:
                if triple:
                    result = 3 % self.modulus
            else:
                result = self.square(result, triple=triple)
            for term in factors.get(bit, ()):
                result = self.multiply(result, term)
        return result


def odd_buckets(arithmetic, inside, radix, factors):
    """Bucket by the next odd weight, including the boundary from 1 to 2b-1."""
    buckets = [None] * radix
    for i, value in enumerate(inside):
        j = (len(inside) - i - 1) % radix
        buckets[j] = arithmetic.multiply(buckets[j], value)
    assert None not in buckets and radix & (radix - 1) == 0
    suffix = total = None
    for value in reversed(buckets[1:]):
        suffix = arithmetic.multiply(suffix, value)
        total = arithmetic.multiply(total, suffix)
    all_values = arithmetic.multiply(suffix, buckets[0])
    joint = arithmetic.multiply(all_values, arithmetic.square(total))
    factors[0].append(joint)
    factors[2].append(total)
    factors[radix.bit_length()].append(buckets[-1])
    return joint


def dyadic_groups(arithmetic, inside, radix, factors):
    """Horner scans on the within-block samples and the boundary samples."""
    sums = [None, None]
    previous = [None, None]
    for i, value in enumerate(inside):
        level, offset = divmod(len(inside) - i - 1, radix)
        group = int(offset == radix - 1)
        if previous[group] is not None:
            sums[group] = arithmetic.square(sums[group], previous[group] - level)
        sums[group] = arithmetic.multiply(sums[group], value)
        previous[group] = level
    assert previous == [0, 0]
    factors[0].append(sums[0])
    return arithmetic.multiply(*sums)


def weighted(values, chunks, first, block, radix, run, modulus):
    results = []
    counts = []
    weights = directions(len(chunks), radix)
    for j in (0, 1):
        arithmetic = Arithmetic(modulus)
        factors = defaultdict(list)
        lead = weights[0][j]
        for bit in range(lead.bit_length()):
            if lead >> bit & 1:
                factors[first + bit].append(values[0])
        correction = sum(w[j] * c for w, c in zip(weights, chunks, strict=True))
        if j == 0:
            acc = odd_buckets(arithmetic, values[1:], radix, factors)
        else:
            acc = dyadic_groups(arithmetic, values[1:], radix, factors)
        result = arithmetic.finish(acc, block, 2 - j, run, factors, correction)
        results.append(result)
        counts.append((arithmetic.squares, arithmetic.products, correction.bit_length()))
    return results, counts


def trajectory(seed, chunks, first, block, modulus):
    samples = [seed]
    for i, chunk in enumerate(chunks):
        width = first if i == 0 else block
        samples.append(pow(samples[-1], 1 << width, modulus) * pow(3, chunk, modulus) % modulus)
    return samples


def arithmetic_checks():
    rng = Random(202612210511)
    checked = 0
    maxima = [0, 0, 0]
    specs = [(4, 7, 10, 2, 3), (5, 11, 19, 4, 5), (FIRST, MIXED, TRANSITIONS, RADIX, RUN)]
    for first, block, count, radix, run in specs:
        columns = directions(count, radix)
        rows = list(zip(*columns))
        saturation = [(1 << first) - 1] + [(1 << block) - 1] * (count - 1)
        random_chunks = [rng.getrandbits(c.bit_length()) for c in saturation]
        crossing = random_chunks[:count // 2] + [0] * (count - count // 2)
        for modulus, chunks in product((25, 77, 1009), (saturation, [0] * count, random_chunks, crossing)):
            good = trajectory(3, chunks, first, block, modulus)
            for samples in (good[:-1], [rng.randrange(modulus) for _ in range(count)], [0] * count):
                results, costs = weighted(samples, chunks, first, block, radix, run, modulus)
                assert results == [direct(samples, row, first, block, chunks, modulus) for row in rows]
                if samples == good[:-1]:
                    assert results == [good[-1]] * 2
                if block == MIXED:
                    for j in range(3):
                        maxima[j] = max(maxima[j], sum(row[j] for row in costs))
                checked += 1
    maxima[1] += 1  # spare product from the reference tariff
    assert maxima == [3408, 1425, 3228], maxima
    print("Scalar comparisons, full-span max squares/products/correction bits", checked, maxima)
    return maxima


def direction_checks():
    weights = directions(TRANSITIONS, RADIX)
    assert (TRANSITIONS, FIRST) == (662, 1552)
    assert weights[0] == (11, 2**41) and weights[-1] == (1, 1)
    assert all(0 < w < 1 << LIMIT_BITS for pair in weights for w in pair)
    determinants = [abs(a * d - b * c) for (a, b), (c, d) in combinations(weights, 2)]
    assert 0 < min(determinants) <= max(determinants) < 1 << LIMIT_BITS
    assert all(min(direct_exponents(row, MIXED)) > 333192839 for row in zip(*weights))
    print("Determinant count, range", len(determinants), min(determinants), max(determinants))
    minimum = 332192807 - 2 - 372 - MAX_EXTRA
    assert 316 * SPAN + PLAIN < minimum < 333192839 < 318 * SPAN
    assert 333192839 - 2**23 < 310 * SPAN
    for total in (minimum, 317 * SPAN, 317 * SPAN + 1, 317 * SPAN + PLAIN, 333192838):
        spans = list(lengths(total, PLAIN))
        assert sum(spans) == total and len(spans) <= 318
        assert spans[:316] == [SPAN] * 316 and min(spans) > PLAIN
        assert sum(spans[310:]) > LIMIT_BITS
    print("Minimum steps, guaranteed post-mixed steps", minimum, minimum - 310 * SPAN)

    # Three errors (1,-2,1) in a cyclic 5^40 subgroup pass both linear sums.
    for row in zip(*weights[-3:]):
        assert row[0] - 2 * row[1] + row[2] == 0
    assert 5**19 < 1 << LIMIT_BITS < 5**20
    noise = (pow(2, MIXED, 5**40) - 1)**2
    assert gcd(noise, 5**40) == 25
    assert noise * 5**(19 + 16) % 5**40 != 0
    print("Physical three-error overload, residual order after maximal 5-side", 5**(40 - 2 - 19 - 16))


def component_powers(modulus):
    powers = []
    for p in primes_through(modulus):
        part = 1
        while modulus % p == 0:
            part *= p
            modulus //= p
        if part > 1:
            powers.append((p, part))
    assert modulus == 1
    return powers


def fault_checks():
    first, block, radix, count = 1, 3, 2, 4
    columns = directions(count, radix)
    rows = list(zip(*columns))
    determinants = [abs(a * d - b * c) for (a, b), (c, d) in combinations(columns, 2)]
    bound = lcm(*determinants, *rows[0], *rows[1])
    assert bound == 60
    chunks = (1, 3, 4, 0)
    counts = Counter()
    for modulus in (5, 7, 8, 11, 20, 25):
        components = component_powers(modulus)
        factors = [pow(3, c, modulus) for c in chunks]
        transitions = [[pow(a, 1 << (block if j else first), modulus) * factor % modulus
                        for a in range(modulus)] for j, factor in enumerate(factors)]
        tables = []
        for row in rows:
            exponents = [row[0] << first, *direct_exponents(row, block)]
            tables.append([[pow(a, e, modulus) for a in range(modulus)] for e in exponents])
        corrections = [pow(3, sum(w * c for w, c in zip(row, chunks, strict=True)), modulus)
                       for row in rows]
        for seed in range(modulus):
            expected = trajectory(seed, chunks, first, block, modulus)[-1]
            for faults in range(3):
                for locations in combinations(range(count), faults):
                    for replacements in product(range(1, modulus), repeat=faults):
                        sample = [seed]
                        changes = dict(zip(locations, replacements, strict=True))
                        for j in range(count):
                            sample.append((transitions[j][sample[-1]] + changes.get(j, 0)) % modulus)
                        responses = []
                        for correction, table in zip(corrections, tables, strict=True):
                            rhs = correction
                            for powers, value in zip(table, sample[:-1], strict=True):
                                rhs = rhs * powers[value] % modulus
                            responses.append(rhs == sample[-1])
                        counts["fault patterns"] += 1
                        if not faults:
                            assert all(responses)
                        if not sample[-1]:
                            counts["zero"] += 1
                            continue
                        # Count exactly the damaged-row subsets that could give acceptance.
                        masks = sum(faults + len(mask) <= 2 and all(ok or j in mask
                                    for j, ok in enumerate(responses))
                                    for width in range(3) for mask in combinations((0, 1), width))
                        if not masks:
                            continue
                        counts["accepted masks"] += masks
                        for prime, power in components:
                            endpoint = sample[-1] % power
                            if endpoint % prime == 0:
                                assert endpoint == 0
                                counts["saturated"] += masks
                            else:
                                assert all(value % prime for value in sample)
                                assert pow(endpoint, bound, power) == pow(expected, bound, power)
                                if endpoint != expected % power:
                                    counts["wrong unit"] += masks
                                    ratio = endpoint * pow(expected, -1, power) % power
                                    if pow(ratio, 15, power) != 1:
                                        counts["even part"] += masks
                                    if pow(ratio, 4, power) != 1:
                                        counts["odd part"] += masks
    assert all(counts[name] for name in ("even part", "odd part", "saturated"))
    # Three transition faults, both rows intact, order eleven survives the correction.
    samples = [1]
    for change in (0, 2, 1, -5):
        samples.append(pow(samples[-1], 8, 23) * pow(2, change, 23) % 23)
    assert all(direct(samples[:-1], row, first, block, [0] * count, 23) == samples[-1] for row in rows)
    assert pow(samples[-1], bound, 23) != 1
    print("Tiny bound, tests, overload endpoint", bound, dict(counts), samples[-1])


def terminal_checks():
    counts = Counter()
    # s=2,L=2 gives three plain squares after the mixed power, enough to clear v2(60).
    for d in range(5, 36, 2):
        if d % 3 == 0:
            continue
        m = (4 * d)**2
        modulus = m + 1
        divisors = [p for p in primes_through(d) if d % p == 0]
        w = prod(divisors)
        g = gcd(15, d**2)
        h = 15 // g
        assert gcd(h, m) == 1 and m % (2 * w * g) == 0
        prime = all(modulus % p for p in primes_through(isqrt(modulus)))
        original = pow(3, m // (2 * w), modulus)

        def decision(value):
            return (pow(value, w, modulus) == modulus - 1,
                    tuple(pow(value, w // r, modulus) != modulus - 1 for r in divisors))

        baseline = decision(original)
        counts["inputs"] += 1
        counts["primes"] += prime
        for z in range(1, modulus):
            if pow(z, 60, modulus) != 1:
                continue
            counts["roots"] += 1
            noise = pow(z, 8, modulus)
            actual = pow(pow(3, m // (2 * w * g), modulus) * noise, g, modulus)
            assert pow(actual, h, modulus) == pow(pow(3, h, modulus), m // (2 * w), modulus)
            sign, sides = decision(actual)
            if prime:
                assert actual == original and (sign, sides) == baseline
                counts["uncorrected changes"] += decision(original * noise % modulus) != baseline
            if sign:
                assert decision(pow(actual, h, modulus)) == (sign, sides)
                assert prime or not all(sides)
                counts["complete"] += all(sides)
    assert counts["uncorrected changes"] and counts["complete"]
    print("Small terminal controls", dict(counts))


def price(maxima):
    # References are rounded to .001 in gfn_order_remainders.md. Carry rounding
    # uncertainty outward at the end. The admission rules and quotas stay fixed.
    baselines = (
        ("archived", 1653816, "99994.987"), ("archived .99", 1670546, "100986.460"),
        ("peak", 1653856, "114396.698"), ("peak .99", 1670641, "115537.094"),
        ("adverse", 1653856, "115810.690"), ("adverse .99", 1670641, "116965.235"),
    )
    old_mixed = D(str(interval(MIXED, True)[0]))
    plain = D(str(interval(PLAIN, False)[0]))
    tail = D(str(cap(PLAIN, 2, 2, False, RATES)))
    base = D(str(seconds((maxima[0], maxima[1], INTERIORS + 2, 3))))
    # Allow 32 additional wide copies at the product tariff and one extra second.
    loaded = base + 32 * D(str(RATES[1])) / 1000 + 1
    assert loaded < plain < old_mixed < tail
    terminal = D(str(seconds((MAX_EXTRA - 1, MAX_EXTRA - 1, 1, 1))))
    added = 3 * terminal + 60
    # Round the improvement down to a second per job, including the change of cap rounding.
    delta = (310 * (old_mixed - plain) - added - D(".000002")).to_integral_value(rounding=ROUND_FLOOR)
    assert delta > 0
    # D0/P0 < 2300 for all four virtual selections. Allow all 12,000 terminal retries
    # plus the 41 + 164 fixed paths, including the independent replay premium.
    assert D("4172822559") / D("1847545") < 2300
    reserved = (D("1.05") * 12000 + D("1.10") * 205) * added
    print("Seconds old, new, loaded, plain, tail", *(round(x, 9) for x in (old_mixed, base, loaded, plain, tail)))
    print("Extra per terminal copy, per job, saved seconds per full job, reserved seconds",
          terminal, added, delta, reserved)
    for name, jobs, bill in baselines:
        saving = (jobs - 2300) * delta - reserved
        baseline = D(bill)
        revised = (baseline + D(".0005") - saving / YEAR).quantize(D(".001"), rounding=ROUND_CEILING)
        gain = baseline - D(".0005") - revised
        attempts = 310 * jobs + D("1.05") * 3322566
        margin = gain * YEAR / attempts
        assert gain > 0 and margin > 0
        print("Price, quota, ceiling, saved lower, percent, speedup, margin per span",
              name, jobs, revised, gain, round(100 * gain / baseline, 6),
              round((baseline - D(".0005")) / revised, 8), round(margin, 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    direction_checks()
    maxima = arithmetic_checks()
    fault_checks()
    terminal_checks()
    price(maxima)
