"""Small integer controls for signed support thinning on the wide norm step."""

from collections import Counter, defaultdict
from fractions import Fraction
from math import gcd, isqrt, lcm, log, prod


def primes_to(limit):
    sieve = bytearray([1]) * (limit + 1)
    sieve[:2] = b"\0\0"
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            sieve[p * p::p] = bytes((limit - p * p) // p + 1)
    return sieve


def norm_index(x, z):
    return 2 * x * x + x + 9 * z * z - 2 * z


def chi(p):
    return 1 if p % 8 in (1, 3) else -1


def factor(n):
    p = 2
    while p * p <= n:
        if n % p == 0:
            exponent = 0
            while n % p == 0:
                n //= p
                exponent += 1
            yield p, exponent
        p += 1
    if n > 1:
        yield n, 1


def sieve_square(level, modulus):
    divisors = {}
    for d in range(1, level + 1):
        factors = list(factor(d))
        if gcd(d, 6 * modulus) == 1 and all(e == 1 for _, e in factors):
            divisors[d] = [p for p, _ in factors]
    density = {}
    for p, factors in divisors.items():
        if len(factors) == 1:
            count = sum((72 * norm_index(x, z) + 17) % p == 0
                        for x in range(p) for z in range(p))
            assert count == p + (p - 1) * chi(p)
            assert count != p - (p - 1) * chi(p)
            density[p] = Fraction(count, p * p)
    h = {d: prod(density[p] / (1 - density[p]) for p in fs)
         for d, fs in divisors.items()}
    normalizer = sum(h.values())
    weights = {}
    for d, fs in divisors.items():
        inner = sum(value for m, value in h.items() if d * m <= level and gcd(m, d) == 1)
        weights[d] = (-1)**len(fs) * inner / normalizer * prod(1 / (1 - density[p]) for p in fs)
        assert abs(weights[d]) <= 1
    assert weights[1] == 1
    main = sum(weights[d] * weights[e] * prod(density[p] for p in set(fs + gs))
               for d, fs in divisors.items() for e, gs in divisors.items())
    assert main == 1 / normalizer
    bound = isqrt(level)
    reps = Counter(a * a + 2 * b * b for a in range(-bound, bound + 1)
                   for b in range(-bound, bound + 1))
    by_radical = Counter()
    for n in range(1, level + 1):
        factors = list(factor(n))
        ideals = prod(e + 1 if chi(p) == 1 else int(e % 2 == 0)
                      for p, e in factors if p != 2)
        assert reps[n] == 2 * ideals
        if gcd(n, 6 * modulus) == 1:
            by_radical[prod(p for p, _ in factors)] += Fraction(ideals, n)
    assert all(value <= h[d] for d, value in by_radical.items())
    assert sum(by_radical.values()) <= normalizer
    if level >= 25 and gcd(modulus, 5) == 1:
        assert reps[5] == 0 and by_radical[5] >= Fraction(1, 25)
    return weights


def selected(x, z, seed, rank, modulus):
    # A fixed mask of the observed residues followed by a convex half-plane.
    key = (x % modulus + 3 * (z % modulus) + seed % modulus + rank) % 7
    return key < 4 and 2 * x + z <= 20


def check_cells(sieve):
    base, dyadic, step, size = 1000, 32, 1225, 2
    end = base + dyadic * step * size
    bound = isqrt(end) + 1
    levels = defaultdict(list)
    for x in range(-bound, bound + 1):
        for z in range(-bound, bound + 1):
            t = norm_index(x, z)
            if base <= t < end and (t - base) % dyadic == 0:
                levels[t].append((x, z))
    totals = Counter()
    for modulus in (1, 5, 7, 11, 25, 16, 30, 48, 56):
        two = modulus & -modulus
        odd = modulus // two
        assert dyadic % two == 0
        weights = sieve_square(65, modulus)
        lcms = {lcm(d, e) for d in weights for e in weights}
        raw, passed = Counter(), Counter()
        for t, sites in levels.items():
            rank, seed = divmod((t - base) // dyadic, step)
            label = 72 * t + 17
            if gcd(label, modulus) > 1:
                continue
            for x, z in sites:
                cell = (z % two, seed % two, x % odd, z % odd)
                seed_odd = ((norm_index(cell[2], cell[3]) - base)
                            * pow(dyadic, -1, odd) - rank * step) % odd
                assert seed_odd == seed % odd
                admissible = [xx for xx in range(two)
                              if (norm_index(xx, cell[0]) - base) % two == 0]
                assert admissible == [x % two]
                totals["cells"] += 1
                if selected(x, z, seed, rank, modulus):
                    raw[label] += 1
                    if gcd(label, step) == 1:
                        passed[label] += 1
        direct = Counter()
        for seed in range(step):
            for rank in range(size):
                t = base + dyadic * (seed + rank * step)
                label = 72 * t + 17
                if gcd(label, step * modulus) == 1:
                    for x, z in levels[t]:
                        if selected(x, z, seed, rank, modulus):
                            direct[label] += 1
        assert direct == passed
        primes = sum(count for label, count in passed.items() if sieve[label])
        assert all(count == 1 for label, count in passed.items() if sieve[label])
        square = sum(count * sum(w for d, w in weights.items() if label % d == 0)**2
                     for label, count in raw.items())
        counts = {d: sum(count for label, count in raw.items() if label % d == 0)
                  for d in lcms}
        expanded = sum(w * v * counts[lcm(d, e)]
                       for d, w in weights.items() for e, v in weights.items())
        assert primes <= square == expanded
        totals["selected"] += sum(passed.values())
        totals["prime sites"] += primes
        totals["expanded terms"] += len(weights)**2
    print("mask and sieve checks", dict(totals))


def check_cancellation(sieve):
    # Distinct split prime products, with the same dyadic progression throughout.
    maximum = 2**22
    labels = set()
    for p in range(13, isqrt(maximum) + 1):
        if not sieve[p] or chi(p) < 0:
            continue
        q0 = (17 * pow(p, -1, 288)) % 288
        q0 += ((p - q0) // 288 + 1) * 288
        for q in range(q0, maximum // p + 1, 288):
            if sieve[q] and chi(q) == 1:
                labels.add(p * q)
    sites = defaultdict(list)
    bound = isqrt(maximum // 72) + 1
    for x in range(-bound, bound + 1):
        for z in range(-bound, bound + 1):
            label = 72 * norm_index(x, z) + 17
            if label in labels:
                sites[label].append((x, z))
    assert len(sites) == len(labels) and all(len(v) == 2 for v in sites.values())
    print("actual two-site semiprimes", len(labels))
    for modulus in (5, 7, 11, 25):
        edges = defaultdict(set)
        single_branch_errors = 0
        for pair in sites.values():
            a, b = [(x % modulus, z % modulus) for x, z in pair]
            edges[a].add(b)
            edges[b].add(a)
            single_branch_errors += (a[0] == 0) != (b[0] == 0)
        unseen = {(x, z) for x in range(modulus) for z in range(modulus)
                  if gcd(72 * norm_index(x, z) + 17, modulus) == 1}
        components = odd = 0
        while unseen:
            start = unseen.pop()
            colors = {start: 0}
            stack = [start]
            has_odd_cycle = False
            while stack:
                a = stack.pop()
                for b in edges[a]:
                    assert (norm_index(*a) - norm_index(*b)) % modulus == 0
                    if b in colors:
                        has_odd_cycle |= colors[a] == colors[b]
                    else:
                        unseen.remove(b)
                        colors[b] = 1 - colors[a]
                        stack.append(b)
            components += 1
            odd += int(has_odd_cycle)
        phi = sum(gcd(j, modulus) == 1 for j in range(modulus))
        print("modulus, unit fibres, components, odd components, mask errors",
              modulus, phi, components, odd, single_branch_errors)
        assert components == odd == phi and single_branch_errors > 0


def physical_limits():
    h, s, r, height = 332192809, 221461820, 166096404, 27681700
    log_level = height * log(2)
    ratio = h * log(2) / (log_level - 4)
    error_bits = r - s + 1024 + 256 + 2 * height + 2 * 25 + 7
    assert 1 + log_level < 2**25 and error_bits < -670
    assert ratio < 12.001 and 12.001 / .99999 < 12.002
    p = Fraction(14288242912, 10**17)
    maximum = Fraction(12001, 1000) * p
    print("sieve ratio, rounding bits", ratio, error_bits)
    for slots, divisor in ((8650752, 32), (2**24, 64)):
        print("slots, thinning, success ceiling", slots, divisor, float(slots * maximum / divisor))
    print("necessary expected selected sites", float(Fraction(1, 2) / p / Fraction(12002, 1000)))


if __name__ == "__main__":
    primality = primes_to(6_000_000)
    check_cells(primality)
    check_cancellation(primality)
    physical_limits()
