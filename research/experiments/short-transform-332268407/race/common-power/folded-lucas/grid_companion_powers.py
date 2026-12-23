"""Compare modular powers on the visualizer's parallel diagonals and larger screens."""
from math import gcd, lcm, prod, sqrt
from statistics import median
from subprocess import run
from time import process_time

from flint import fmpz

from grid_companion_digit import SHIFTS, strong
from mersenne_grid_selection import GRID, LAST, WIDTH

BASE = fmpz(3)
# The center uses the Proth half exponent. Neighbors start at the odd exponent.
DIVISORS = [2] + [(u - 1) & (1 - u) for u in SHIFTS[1:]]
COMMON = lcm(*DIVISORS)
assert COMMON == 64


def finish(n, r, slot):
    if slot == 0:
        return r == n - 1
    if r == 1:
        return True
    divisor = DIVISORS[slot]
    while True:
        if r == n - 1:
            return True
        if divisor == 2:
            return False
        divisor //= 2
        r = r * r % n


def separate(y, a, moduli):
    return [pow(BASE, a * (n - 1) // d, n)
            for n, d in zip(moduli, DIVISORS)]


def shared(y, a, moduli, size):
    # Round the smallest offset down, so all corrections are nonnegative.
    margin = (a * (1 - min(SHIFTS)) + COMMON - 1) // COMMON
    prefix = y // COMMON - margin
    results = []
    for start in range(0, len(moduli), size):
        block = moduli[start:start + size]
        if len(block) == 1:
            results.append(pow(BASE, a * (block[0] - 1) // DIVISORS[start], block[0]))
            continue
        common = pow(BASE, prefix, prod(block))
        for j, n in enumerate(block, start):
            divisor = DIVISORS[j]
            correction = (COMMON * margin + a * (SHIFTS[j] - 1)) // divisor
            residue = pow(common % n, COMMON // divisor, n)
            results.append(residue * pow(BASE, correction, n) % n)
    return results


def viewer_sieve(last, program):
    """Run the actual visualizer's progression code, preserving raw pixel bytes."""
    source = GRID.with_name("Explore Prime Grid.html").read_text()

    def section(first, last):
        pos = source.index(first)
        return source[pos:source.index(last, pos)]

    js = f"const last={last};\n" + section("const small = [];", "function at(n")
    js += section("const inverseByStride=", "function primeLine(")
    return run(["rtk", "proxy", "node", "-"], input=(js + program).encode(),
               capture_output=True, check=True).stdout


def viewer_lines(residue=5):
    """Sample 33 parallel progressions in the original grid without wrapping."""
    step = WIDTH + 1
    lo = (1 - min(SHIFTS) + step - 1) // step
    hi = (LAST - max(SHIFTS)) // step
    assert residue in (2, 5)
    first = lo + (residue - lo) % 6
    ks = range(first, hi + 1, 6)
    data = viewer_sieve(LAST, f"""
    for (const u of {SHIFTS}) {{
      const line=primeProgression({ks[-1]*step}+u,{len(ks)},{6*step});
      process.stdout.write(line.reverse());
    }}
    """)
    assert len(data) == len(SHIFTS) * len(ks)
    results = []
    for i, k in enumerate(ks):
        y = fmpz(k * step)
        moduli = [y + u for u in SHIFTS]
        primes = list(map(bool, data[i::len(ks)]))
        assert primes == [bool(n.is_prime()) for n in moduli]
        residues = shared(y, 1, moduli, len(SHIFTS))
        assert residues == separate(y, 1, moduli)
        passes = [finish(n, r, j) for j, (n, r) in enumerate(zip(moduli, residues))]
        assert passes == [primes[0]] + [strong(int(n), 1, 3) for n in moduli[1:]]
        assert all(passed or not prime for passed, prime in zip(passes, primes))
        results.append((k, primes, passes))
    return results


def overlap(rows, distance, wheel=1):
    """Count same-sign pairs, keeping each sign, exponent and k block separate."""
    matches = 0
    expected = 0.0
    variance = 0.0
    eligible = 0
    for i in range(1, len(SHIFTS) - 2 * distance):
        j = i + 2 * distance
        assert SHIFTS[j] == SHIFTS[i] * 3**distance
        assert (SHIFTS[j] - SHIFTS[i]) % wheel == 0
        for block in range(12):
            a = block * len(rows) // 12
            b = (block + 1) * len(rows) // 12
            first = second = total = 0
            for k, primes, _ in rows[a:b]:
                if gcd(k * (WIDTH + 1) + SHIFTS[i], wheel) > 1:
                    assert not primes[i] and not primes[j]
                    continue
                first += primes[i]
                second += primes[j]
                matches += primes[i] and primes[j]
                total += 1
            eligible += total
            expected += first * second / total
            variance += first * second * (total - first) * (total - second) / (total**2 * (total - 1))
    # At gap 12 no line participates in two pairs, so the conditional
    # hypergeometric variances add under independent within-line permutations.
    return eligible, matches, expected, sqrt(variance) if distance == 12 else None


def spacing():
    wheel = 5 * 7 * 13 * 73
    assert 3**12 - 1 == 16 * wheel
    groups = [viewer_lines(residue) for residue in (5, 2)]
    # Distinct offsets never wrap onto any other scan line.
    assert len({u % (WIDTH + 1) for u in SHIFTS}) == len(SHIFTS)
    for rows in groups:
        print("Grid first and last k, rows, positions", rows[0][0], rows[-1][0], len(rows),
              len(rows) * len(SHIFTS))
        print("Grid primes, center primes, passes",
              sum(sum(p) for _, p, _ in rows), sum(p[0] for _, p, _ in rows),
              sum(sum(b) for _, _, b in rows))
        scores = [overlap(rows, d) for d in range(1, 16)]
        ratios = [found / expected for _, found, expected, _ in scores]
        print("Ratios by exponent spacing", [round(x, 4) for x in ratios])
        print("Highest spacing", 1 + ratios.index(max(ratios)))
        print("Gap 12 total, found, expected, SD", scores[11])
        print("After small-prime exclusions", overlap(rows, 12, wheel))
    return groups


def benchmark(m, label):
    odd = lcm(*(k for k in range(1, 48, 2) if k % 3)) ** 2
    assert m % 2 and odd < 1 << m and odd % (label * label) == 0
    y = fmpz(odd) << m
    moduli = [y // label + u for u in SHIFTS]
    assert moduli[0] % 24 == 17
    reference = separate(y, label, moduli)
    answers = [finish(n, r, j) for j, (n, r) in enumerate(zip(moduli, reference))]
    primes = [bool(n.is_prime()) for n in moduli]
    assert answers[0] == primes[0]
    assert answers[1:] == [strong(int(n), label, 3) for n in moduli[1:]]
    assert all(answer or not prime for answer, prime in zip(answers, primes))
    sizes = [1, 2, 3, 11, 33]
    times = {size: [] for size in sizes}
    for i in range(len(sizes)):
        for size in sizes[i:] + sizes[:i]:
            start = process_time()
            if size == 1:
                residues = separate(y, label, moduli)
            else:
                residues = shared(y, label, moduli, size)
            passed = [finish(n, r, j) for j, (n, r) in enumerate(zip(moduli, residues))]
            times[size].append(1000 * (process_time() - start))
            assert residues == reference and passed == answers
    medians = [median(times[size]) for size in sizes]
    print("m, A, bits, primes, median ms, shared/direct", m, label, moduli[0].bit_length(),
          sum(primes), [round(t, 4) for t in medians], [round(t / medians[0], 2) for t in medians[1:]])


if __name__ == "__main__":
    start = process_time()
    spacing()
    print("Block sizes 1 2 3 11 33")
    for exponent, label in [(139, 47), (401, 23), (913, 41), (1937, 35)]:
        benchmark(exponent, label)
    print("Python CPU s", process_time() - start)
