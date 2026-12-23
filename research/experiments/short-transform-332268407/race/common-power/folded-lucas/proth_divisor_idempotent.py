"""Two counts over Z/P for the subset-product family. No full-width search."""

from collections import Counter, defaultdict
from itertools import combinations
from math import gcd, isqrt, prod
from random import Random
from time import process_time

from flint import fmpz

from proth_divisor_order import M, WIDTH, family
from proth_divisor_recurrence import CUTOFF, factor_table


ELL = (1 << 160) + 7   # Fixed replay point, not a random draw.
RADIX = 1 << (WIDTH + 1)
LIMIT = 1 << WIDTH
UPPER_BITS = M + 3225


def decode(first, second, ell=ELL, radix=RADIX):
    """Read leading digits. None signals overflow, or a degenerate zero pair."""
    for size in range(3):
        if first % ell:
            break
        if second % ell:
            raise ValueError("inconsistent valuations")
        first //= ell
        second //= ell
    else:
        return None
    tag = second * pow(first, -1, ell) % ell
    if (tag - 1) % radix:
        raise ValueError("invalid product of tags")
    pair, total = divmod((tag - 1) // radix, radix)
    if size == 0 and tag == 1:
        return []
    if size == 1 and pair == 0 and total < radix // 2:
        return [total]
    discriminant = total*total - 4*pair
    if size == 2 and discriminant > 0:
        gap = isqrt(discriminant)
        if gap*gap == discriminant and (total + gap) % 2 == 0:
            labels = [(total - gap)//2, (total + gap)//2]
            if 0 <= labels[0] < labels[1] < radix // 2:
                return labels
    raise ValueError("invalid hit positions")


def direct_counts(m, positions, ell, radix):
    """Sum global assignments on tiny rings without factoring the modulus."""
    numbers = {j: 1 + (h << m) for j, h in positions.items()}
    ring = prod(numbers.values())
    assert ring <= 500_000
    masks = [e for e in range(ring) if e*(e-1) % ring == 0]
    modulus = ell**3
    u = -pow(2, m, modulus) % modulus

    def combine(left, right):
        # Options from the two menus must occupy disjoint idempotents.
        out = defaultdict(int)
        for e, x in left.items():
            for f, y in right.items():
                if e*f % ring == 0:
                    key = (e+f) % ring
                    out[key] = (out[key] + x*y) % modulus
        return out

    def choices(count, n):
        # One color is available on any support satisfying e*n = 0.
        block = {e: 1 for e in masks if e*n % ring == 0}
        result = {0: 1}
        while count:
            if count & 1:
                result = combine(result, block)
            count >>= 1
            if count:
                block = combine(block, block)
        return result

    values = []
    for step in (0, radix):
        ways = {0: 1}
        for j, h in positions.items():
            count = u*h - 1 + ell*(1 + step*j)
            ways = combine(ways, choices(count, numbers[j]))
        # ey=0 gives gcd(e,P) choices, including all P choices for e=0.
        values.append(sum(gcd(e, ring)*v for e, v in ways.items()) % modulus)
    return tuple(values)


def local_counts(m, positions, ell, radix):
    """Reference using the actual prime powers of the small product."""
    numbers = {j: 1 + (h << m) for j, h in positions.items()}
    values = [1, 1]
    for r, exponent in fmpz(prod(numbers.values())).factor():
        power = int(r)**exponent
        matched = [j for j, n in numbers.items() if n % power == 0]
        assert len(matched) <= 1
        for i, step in enumerate((0, radix)):
            count = power
            if matched:
                j = matched[0]
                count += ell*(1 + step*j) - numbers[j]
            values[i] = values[i]*count % ell**3
    return tuple(values)


def controls():
    direct = groups = 0
    tally = Counter()
    # One-, two- and three-label selections in the first three subset bits.
    multipliers = [1, 7, 13, 91, 19, 133, 247, 1729]
    ell = (1 << 31) - 1
    radix = 16
    assert fmpz(ell).is_prime() and ell > (1 + 7*radix)*(1 + 6*radix)
    for m in range(4, 17, 2):
        indices = [j for j, h in enumerate(multipliers) if h < 1 << m]
        for size in range(1, len(indices) + 1):
            for labels in combinations(indices, size):
                positions = {j: multipliers[j] for j in labels}
                inputs = {j: 1 + (h << m) for j, h in positions.items()}
                hits = [j for j, n in inputs.items() if pow(3, (n-1)//2, n) == n-1]
                assert hits == [j for j, n in inputs.items() if fmpz(n).is_prime()]
                ref = local_counts(m, positions, ell, radix)
                if prod(inputs.values()) <= 500_000:
                    assert direct_counts(m, positions, ell, radix) == ref
                    direct += 1
                assert decode(*ref, ell, radix) == (hits if len(hits) <= 2 else None)
                tally[min(len(hits), 3)] += 1
                groups += 1
    # 65=5*13 gives a deliberate collision because 3 divides 65-5.
    false_hit = direct_counts(6, {0: 1}, 3, 2)
    assert false_hit == (12, 12) and decode(*false_hit, 3, 2) == [0]
    assert pow(3, 32, 65) != 64
    print("Direct global counts, grouped controls, sizes 0/1/2/3+:", direct, groups, sorted(tally.items()))


def planted():
    rng = Random(332_192_816)
    assert fmpz(ELL).is_prime() and RADIX*(LIMIT-1)+1 < 1 << 53
    tests = [[], [0], [LIMIT-1], [0, LIMIT-1], [LIMIT-2, LIMIT-1]]
    for size in (1, 2, 3):
        tests.extend(sorted(rng.sample(range(LIMIT), size)) for _ in range(512))
    for labels in tests:
        common = rng.randrange(1, ELL)
        values = []
        for step in (0, RADIX):
            value = common + ELL*rng.randrange(ELL**2)
            for j in labels:
                value *= ELL*(1 + step*j) + ELL**3*rng.randrange(ELL)
            values.append(value % ELL**3)
        assert decode(*values) == (labels if len(labels) <= 2 else None)
    print("Prize-width planted sets:", len(tests))


def padded_factor(d):
    """A singleton counter with an arbitrary odd output base can factor d=pq."""
    m = (18*d).bit_length()
    m += m % 2
    b = 1 << m
    start = -pow(b, -1, d) % d
    start += d*((1-start)*pow(d, -1, 6) % 6)
    for i in range(3):
        h = start + 6*d*i
        n = 1 + b*h
        k = n//d
        assert n == k*d and 0 < h < b and h % 6 == 1
        if k % d in (0, 1):
            continue
        for candidate in (k, k-1):
            factor = gcd(candidate, d)
            if factor > 1:
                return factor, "gcd"
        # This is the hypothetical query, simulated by local factorization.
        first = local_counts(m, {0: h}, d, 2)[0]
        assert first % d == 0
        total = (first//d - k)*pow(k*(1-k), -1, d) % d
        gap = isqrt(total*total - 4*d)
        return (total - gap)//2, "score"
    raise AssertionError("three distinct padding residues required")


def padding_checks():
    primes = [p for p in range(5, 53) if fmpz(p).is_prime()]
    methods = Counter()
    for p, q in combinations(primes, 2):
        factor, method = padded_factor(p*q)
        assert factor in (p, q)
        methods[method] += 1
    print("Padding reduction on small semiprimes:", dict(methods))


def subset_residues(factors, modulus):
    residues = [1]
    for p in factors:
        a = p % modulus
        residues += [x*a % modulus for x in residues]
    return residues


def incidence(left, right, modulus):
    """Count all h with 1+B h=0 mod modulus, retaining the label if unique."""
    first = subset_residues(left, modulus)
    counts = Counter(first)
    inverses = [pow(p, -1, modulus) for p in right]
    target = -pow(2, -M, modulus) % modulus
    total = 0
    match = None
    for index, residue in enumerate(subset_residues(inverses, modulus)):
        needed = target*residue % modulus
        hits = counts[needed]
        if hits:
            total += hits
            if total == 1:
                match = first.index(needed) + (index << len(left))
    return total, match if total == 1 else None


def trial_profiles(factors):
    """Incidences at each power of a trial prime and its sole label, if any."""
    trials = [p for p in range(2, CUTOFF+1) if fmpz(p).is_prime()]
    trials += sorted(factor_table())
    assert len(set(trials)) == len(trials) == 401
    assert not set(factors).intersection(trials)
    for p in trials:
        if p == 2:
            yield p, [], None
            continue
        power = p
        incidences = []
        owner = None
        while True:
            count, label = incidence(factors[:13], factors[13:], power)
            if not count:
                break
            if not incidences:
                owner = label
            incidences.append(count)
            power *= p
        yield p, incidences, owner


def known_part():
    """Calculate only the contribution from the 401 previously tested primes."""
    factors = family()
    modulus = ELL**3
    b = pow(2, M, modulus)
    scores = [1, 1]
    levels = Counter()
    private = []
    shared = absent = 0
    for p, incidences, owner in trial_profiles(factors):
        exponent = sum(incidences)
        if not exponent:
            absent += 1
            continue
        for depth, count in enumerate(incidences, 1):
            levels[depth] += count
        local = pow(p, exponent, modulus)
        if owner is None:
            shared += 1
        else:
            h = prod(a for i, a in enumerate(factors) if owner & (1 << i))
            power = p**(exponent+1)
            residue = (1 + h*pow(2, M, power)) % power
            assert residue and residue % (power//p) == 0
            private.append((p, owner, exponent))
            local += ELL - (1 + b*h)
        scores[0] = scores[0]*local % modulus
        if owner is not None:
            local += ELL*RADIX*owner
        scores[1] = scores[1]*local % modulus
    assert scores[0] % ELL == scores[1] % ELL != 0
    assert scores[0] % ELL == 205355156524287033084338668134504035282024646131
    assert (shared, len(private), absent, sum(levels.values())) == (330, 3, 68, 70_720_368)
    print("Shared, private, absent:", shared, private, absent)
    print("Incidences by power, total valuation:", sorted(levels.items()), sum(levels.values()))
    print("Known factors only, two residues:", *scores, sep="\n")
    print("Common leading digit:", scores[0] % ELL)


def bounds():
    # Lower bound for the number of distinct prime components from the lcm.
    for count in (LIMIT, 23_671_234):
        bits = M*count - 649*3**WIDTH
        print("Distinct component floor:", count, bits//UPPER_BITS + 1)
    # Check the integer margins in the random-prime error bound.
    total = LIMIT*UPPER_BITS
    assert total > 50*(1 << 48)
    assert (50*(1 << 32) + total)*UPPER_BITS + 50*total < 50*(1 << 77)
    assert 200_000*160 - 125_506*161 > 69_400*161


if __name__ == "__main__":
    start = process_time()
    controls()
    planted()
    padding_checks()
    bounds()
    known_part()
    print("Single-process CPU seconds:", round(process_time()-start, 3))
