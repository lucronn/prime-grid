"""Diagnose a failed group of repeated-squaring proof points with small side products."""

from collections import Counter
from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations, pairwise, product
from math import exp, expm1, gcd

from mersenne_batched_points import accumulate, charges, rows, run_power, run_products, trajectory
from mersenne_direct_checks import costs
from mersenne_proof_power import proof_points

# Polynomial bases for d bits. The pair property is checked exhaustively below.
POLYNOMIAL = {2: 7, 3: 11, 4: 19, 5: 37, 6: 67, 7: 131, 8: 285, 9: 529, 10: 1033}


def multiply(left, right, polynomial):
    value = 0
    while right:
        if right & 1:
            value ^= left
        right >>= 1
        left <<= 1
        if left.bit_length() == polynomial.bit_length():
            left ^= polynomial
    return value


@lru_cache(maxsize=9)
def codes(size):
    bits = size.bit_length() - 1
    if bits not in POLYNOMIAL or size != 1 << bits:
        raise ValueError("expected a power of two between 4 and 1024")
    polynomial = POLYNOMIAL[bits]
    first = tuple(range(size))
    second = tuple(multiply(multiply(i, i, polynomial), i, polynomial) for i in first)
    third = tuple(i ^ second[i] for i in first)
    return first, second, third


def check_codes():
    pairs = 0
    for bits in POLYNOMIAL:
        size = 1 << bits
        _, cube, mixed = codes(size)
        assert max(Counter(cube).values()) <= 3 and max(Counter(mixed).values()) <= 3
        for delta in range(1, size):
            # Given the first XOR, no two unordered pairs share the second.
            seen = {cube[x] ^ cube[x ^ delta] for x in range(size) if x < (x ^ delta)}
            assert len(seen) == size // 2
            pairs += len(seen)
    print("distinct unordered pairs over nine group sizes", pairs)


@dataclass(frozen=True)
class Signal:
    singleton: bool
    value: int


def signal(global_row, selected, modulus):
    """Cross-multiply: ordinary comparisons may contain nonunits on both sides."""
    a, b = global_row
    split = label = 0
    for bit, (left, right) in enumerate(selected):
        if left != right:
            if left * b % modulus == right * a % modulus:
                label |= 1 << bit
            else:
                split |= 1 << bit
    if not split and a != b:
        return Signal(True, label)
    return Signal(False, split)


def suspects(size, signals, pair):
    """Cover the spans whose endpoints are wrong relative to their observed seeds."""
    labels = codes(size)
    singles = [k for k in pair if signals[k].singleton]
    if singles:
        return {i for i in range(size) if all(labels[k][i] == signals[k].value for k in singles)}
    left, right = pair
    deltas = [0, 0, 0]
    deltas[left], deltas[right] = signals[left].value, signals[right].value
    deltas[3 - left - right] = deltas[left] ^ deltas[right]
    for i in range(size):
        j = i ^ deltas[0]
        if i < j and labels[1][i] ^ labels[1][j] == deltas[1]:
            return {i, j}
    return set()


PAIRS = ((0, 1), (0, 2), (1, 2))


def candidates(size, signals):
    return set().union(*(suspects(size, signals, pair) for pair in PAIRS))


def capture(spans, modulus):
    """Simulate the independently accumulated rows, retaining products only."""
    size = len(spans)
    labels = codes(size)
    products = [[1] * size.bit_length() for _ in range(3)]
    for i, span in enumerate(spans):
        # The ordinary comparisons already need a product per participating
        # mask. Borrow one of those products for the additional full mask.
        for k in range(3):
            acc = accumulate(span, k, modulus)
            products[k][0] = products[k][0] * acc % modulus
            for j in range(1, size.bit_length()):
                if labels[k][i] & (1 << (j-1)):
                    value = acc if k else accumulate(span, 0, modulus)
                    products[k][j] = products[k][j] * value % modulus
    return products


def shifted_seeds(points, gaps, selected, modulus):
    """Bucket equal gaps before applying the common long exponent."""
    buckets = {}
    for i in selected:
        gap = gaps[i]
        buckets[gap] = buckets[gap] * points[i] % modulus if gap in buckets else points[i]
    first, peak = min(buckets), max(buckets)
    value = buckets[peak]
    for gap in range(peak - 1, first - 1, -1):
        value = value * value % modulus
        if gap in buckets:
            value = value * buckets[gap] % modulus
    return value, first


def comparisons(k, products, points, gaps, n, block, modulus):
    """Replay all comparisons from immutable proof points and the retained products."""
    labels = codes(len(gaps))[k]
    for j, acc in enumerate(products):
        # j=0 is the whole group. The other products follow one label bit each.
        selected = [i for i in range(len(gaps)) if not j or labels[i] & (1 << (j-1))]
        if not selected:
            yield 1, 1
            continue
        seeds, first = shifted_seeds(points, gaps, selected, modulus)
        ends = 1
        for i in selected:
            ends = ends * points[i+1] % modulus
        if k:
            # Equivalent to the reduced direct comparison on unit boundaries.
            value = pow(run_power(acc, block - k, modulus), 1 << k, modulus)
            yield ends, value * pow(seeds, 1 << (first + k*n), modulus) % modulus
        else:
            work = pow(acc, 1 << (block - first), modulus) * seeds % modulus
            yield acc * ends % modulus, pow(work, 1 << first, modulus)


def diagnose(products, points, gaps, n, block, modulus):
    size = len(gaps)
    if (len(points) != size + 1 or n < 1 or block < 4 or block % 2
            or not all(1 <= a <= block for a in gaps) or len(products) != 3
            or any(len(stream) != size.bit_length() for stream in products)):
        raise ValueError("incomplete group")
    combined = 1
    for value in points:
        combined = combined * value % modulus
    if gcd(combined, modulus) != 1:
        return None
    result = []
    for k, stream in enumerate(products):
        checks = comparisons(k, stream, points, gaps, n, block, modulus)
        result.append(signal(next(checks), checks, modulus))
    return tuple(result)


def transport(old_seed, corrected_seed, old_end, length, modulus, prior_shift):
    """Test cheap relations on the actual seeds before carrying them to the next point."""
    if corrected_seed == old_seed or corrected_seed == modulus - old_seed:
        return old_end, "matching square", 0
    if corrected_seed == old_seed * old_seed % modulus:
        return old_end * old_end % modulus, "skipped step", 0
    if (modulus & (modulus + 1)) == 0:
        bits = modulus.bit_length()
        shifts = (prior_shift,) if prior_shift else (1, -1, 32, -32, 64, -64)
        for shift in shifts:
            shifted = old_seed * (1 << (shift % bits)) % modulus
            if corrected_seed == shifted or corrected_seed == modulus - shifted:
                distance = shift * pow(2, length, bits) % bits
                return old_end * (1 << distance) % modulus, "rotation", distance
    return None, "replay", 0


def repair(points, lengths, flagged, modulus):
    """Reference only. Use a trusted start and reliable arithmetic on every replay."""
    corrected = [points[0]]
    work = Counter()
    shift = 0
    for i, length in enumerate(lengths):
        value, method = None, "replay"
        if flagged is not None and i not in flagged:
            value, method, shift = transport(points[i], corrected[-1], points[i+1],
                                             length, modulus, shift)
        if value is None:
            shift = 0
            value = pow(corrected[-1], 1 << length, modulus)
        corrected.append(value)
        work[method] += 1
    return corrected, work


def exhaustive():
    gaps, n, block = (1, 4, 2, 3), 2, 4
    lengths = [a + n*block for a in gaps]
    counts, unions, local_errors = Counter(), Counter(), Counter()
    for modulus in (5, 8, 14, 25):
        clean = trajectory(modulus, gaps, block, n, {})
        target = [3] + [s[-1] for s in clean]
        for number in range(3):
            for places in combinations(range(12), number):
                for changes in product(range(1, modulus), repeat=number):
                    spans = trajectory(modulus, gaps, block, n, dict(zip(places, changes)))
                    points = [3] + [s[-1] for s in spans]
                    signals = diagnose(capture(spans, modulus), points, gaps, n, block, modulus)
                    counts["trajectories"] += 1
                    flagged = None
                    if signals is not None:
                        counts["units"] += 1
                        counts["nonunit interiors"] += any(
                            gcd(x, modulus) > 1 for s in spans for x in s[1:-1])
                        bad = {i for i, s in enumerate(spans)
                               if pow(s[0], 1 << lengths[i], modulus) != s[-1]}
                        local_errors[len(bad)] += 1
                        for pair in PAIRS:
                            assert bad <= suspects(len(gaps), signals, pair)
                            counts["intact pairs"] += 1
                        flagged = candidates(len(gaps), signals)
                        unions[len(flagged)] += 1
                    fixed, _ = repair(points, lengths, flagged, modulus)
                    assert fixed == target
    assert counts["intact pairs"] == 87132 and counts["trajectories"] == 54040
    print("exhaustive", dict(counts), "wrong local", dict(local_errors), "unions", dict(unions))


def corrupt_signals():
    for size in (8, 16):
        choices = [Signal(single, value) for single in (False, True) for value in range(size)]
        distribution = Counter()
        for signals in product(choices, repeat=3):
            distribution[len(candidates(size, signals))] += 1
        assert max(distribution) == 6
        print("arbitrary signals", size, sum(distribution.values()), "max", max(distribution))
    witness = tuple(Signal(False, x) for x in (2, 3, 6))
    assert candidates(8, witness) == {0, 2, 3, 5, 6, 7}


def transport_trials():
    # The first endpoint is corrupted. Every later transition follows its old seed.
    size, block, n = 16, 8, 3
    gaps = [1 + (i % block) for i in range(size)]
    lengths = [a + block*n for a in gaps]
    modulus = 8191
    exact = trajectory(modulus, gaps, block, n, {})
    expected = [3] + [s[-1] for s in exact]
    x = exact[0][-1]
    examples = {
        "sign": -x,
        "rotation": 2*x,
        "skipped step": pow(exact[0][-2], 1 << (block-1), modulus),
        "reset": 1,
    }
    for name, wrong in examples.items():
        spans = trajectory(modulus, gaps, block, n, {n: wrong - x})
        assert not all(rows(spans, gaps, block, modulus))
        observed = [3] + [s[-1] for s in spans]
        signals = diagnose(capture(spans, modulus), observed, gaps, n, block, modulus)
        flagged = candidates(size, signals)
        assert flagged == {0}
        fixed, work = repair(observed, lengths, flagged, modulus)
        assert fixed == expected
        assert work["replay"] == (size if name == "reset" else 1)
        print(name, dict(work))


# Freeze the spacings selected in the earlier count comparison before charging recovery.
SPACINGS = {4: 1696, 8: 2208, 16: 3040, 32: 4000, 64: 5504, 128: 7168,
            256: 10848, 512: 15200, 1024: 20000}


def retained(size):
    """Lengths of the new product streams. The first term is the full J0 mask."""
    lengths = [size]
    for channel in codes(size)[1:]:
        for bit in range(size.bit_length() - 1):
            lengths.append(sum((x >> bit) & 1 for x in channel))
    return lengths


def prices(size, lengths):
    """Square equivalents at the previous 10M prices, including a failed-group scan."""
    block = SPACINGS[size]
    low, high = min(lengths), max(lengths)
    n = (low - 1) // block
    assert n == (high - 1) // block
    first, last = low - n*block, high - n*block
    # Allow any minimum and maximum first gap in each group.
    bounds = [charges(size, n, block, a, last - a) for a in range(first, last + 1)]
    base = max(s for s, _ in bounds) + 1.5 * max(m for _, m in bounds)
    streams = retained(size)
    extra = sum(max(0, length - 1) for length in streams)

    # On rejection re-evaluate all comparisons from the saved products. Charge
    # a separate 1 s file read for each required seed and each endpoint.
    bits = size.bit_length() - 1
    squares = (bits + 1) * (block + high - low)
    products = size + 6*bits  # boundary GCD product, then two cross-products per bit
    reads = size + 1
    for count in [size] + [size // 2]*bits:
        products += 2*count
        reads += 2*count
    for k in (1, 2):
        for count in [size] + streams[1 + (k-1)*bits:1 + k*bits]:
            if count:
                squares += block - 1 + last + k*n
                products += 2*count - 1 + run_products(block-k)
                reads += 2*count
    # One extra attempt to square each old seed, plus a possible output square.
    squares += 2*size
    audit = squares + 1.5*products + (196.405363191 + reads) / .007668015
    return base, extra, audit


def saving(size, x, grouped, single, audit, repair_count):
    """Fraction saved when the mean Poisson count per individual span is x."""
    p0 = exp(-size*x)
    p1 = size*x*p0
    detected = -expm1(-size*x)
    # Price every multiple-event group as a full individual replay.
    retained_fraction = p0 + p1 * (1 - repair_count/size)
    first_pass = (grouped + detected*audit) / (size*single)
    return retained_fraction - first_pass*exp(-x)


def threshold(size, length, grouped, single, audit, repair_count):
    low, high = 0, 1
    for _ in range(55):
        mid = (low + high) / 2
        if saving(size, mid, grouped, single, audit, repair_count) > 0:
            low = mid
        else:
            high = mid
    return length / high


def product_faults():
    """Try faults in retained products as well as in the main trajectory."""
    tested = 0
    for size, modulus in ((8, 31), (16, 35)):
        n, block = 2, 4
        gaps = [1 + j%block for j in range(size)]
        lengths = [a + n*block for a in gaps]
        exact = trajectory(modulus, gaps, block, n, {})
        expected = [3] + [s[-1] for s in exact]
        for i, j in combinations(range(size), 2):
            faults = {3*i + 2: -2*exact[i][-1], 3*j + 2: -2*exact[j][-1]}
            spans = trajectory(modulus, gaps, block, n, faults)
            products = capture(spans, modulus)
            observed = [3] + [s[-1] for s in spans]
            for stream in products:
                for r, saved in enumerate(stream):
                    for value in (0, (saved + 1) % modulus):
                        stream[r] = value
                        signals = diagnose(products, observed, gaps, n, block, modulus)
                        flagged = candidates(size, signals)
                        assert {i, j} <= flagged and len(flagged) <= 6
                        assert repair(observed, lengths, flagged, modulus)[0] == expected
                        tested += 1
                    stream[r] = saved
    print("retained product substitutions", tested)


def schedule_test(lengths):
    """Exercise real proof-point gaps using exact small-modulus sample positions."""
    modulus = 1_000_003
    size = len(lengths)
    block = SPACINGS[size]
    n = (min(lengths) - 1) // block
    gaps = [length - n*block for length in lengths]
    spans = []
    step = 0
    for gap, length in zip(gaps, lengths, strict=True):
        positions = [step] + [step + gap + j*block for j in range(n + 1)]
        spans.append([pow(3, pow(2, t, modulus - 1), modulus) for t in positions])
        step += length
        assert positions[-1] == step
    target = [3] + [s[-1] for s in spans]
    for i in (size//4, size-2):
        spans[i][-1] = spans[i+1][0] = modulus - target[i+1]
    points = [3] + [s[-1] for s in spans]
    signals = diagnose(capture(spans, modulus), points, gaps, n, block, modulus)
    flagged = candidates(size, signals)
    assert flagged == {size//4, size-2}
    fixed, work = repair(points, lengths, flagged, modulus)
    assert fixed == target and work["replay"] == 2
    print("native schedule on small modulus", size, "replayed", work["replay"])


def model():
    exponent = 389151821
    lengths = [y - x for x, y in pairwise([0] + proof_points(exponent, 10))]
    for size in (8, 1024):
        schedule_test(lengths[:size])
    length = exponent / len(lengths)
    single = length + sum(s + 1.5*m for s, m in (costs(v, 1024) for v in lengths)) / len(lengths)
    options = {}
    for size, block in SPACINGS.items():
        base, extra, audit = prices(size, lengths)
        group = size*length + base + 1.5*extra
        options[size] = group, audit
        suffix = (size + 1) / 2
        typical = threshold(size, length, group, single, audit, suffix)
        special = threshold(size, length, group, single, audit, 1)
        print("H", size, "B", block, "merges", extra, "audit s", round(audit*.007668015, 2),
              "clean", f"{1-group/(size*single):.5%}",
              "break-even steps persistent / transportable", round(typical), round(special))
    for spacing in (10_000_000, 50_000_000, 100_000_000, 250_000_000, 500_000_000,
                    1_000_000_000, 10_000_000_000):
        choices = [(saving(h, length/spacing, group, single, audit, (h+1)/2), h)
                   for h, (group, audit) in options.items()]
        best, size = max([(0, 1), *choices])
        print("mean spacing", spacing, "best H", size, "saving", f"{best:.5%}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    check_codes()
    transport_trials()
    corrupt_signals()
    product_faults()
    exhaustive()
    model()
