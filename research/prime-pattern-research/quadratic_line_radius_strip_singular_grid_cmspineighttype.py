"""Eight-position orbits and a periodic-weight obstruction on one signed shell."""

from collections import Counter
from functools import cache
from itertools import combinations_with_replacement, product
from math import comb, factorial, gcd, isqrt, prod

from quadratic_line_radius_strip_singular_grid_cmspinjoin import raw_labels
from quadratic_line_radius_strip_singular_grid_cmspinpanels import log_table
from quadratic_line_radius_strip_singular_grid_cmspintail import divisors, factors


def certify(n):
    """Lucas certificates for the small controls; skip hard-to-certify candidates."""
    if n <= 3:
        return n in (2, 3)
    if n % 2 == 0 or pow(2, n-1, n) != 1:
        return False
    remaining = n-1
    primes = []
    for p in range(2, 4097):
        if p*p > remaining:
            break
        if remaining % p == 0:
            primes.append(p)
            while remaining % p == 0:
                remaining //= p
    if remaining > 1:
        if not certify(remaining):
            return False
        primes.append(remaining)
    for p in primes:
        if not any(pow(a, n-1, n) == 1 and gcd(pow(a, (n-1)//p, n)-1, n) == 1
                   for a in range(2, 32)):
            return False
    return True


SIGNATURE = ((281, 1), (241, 2), (41, 4))


def root_classes(bound, subset):
    roots, step = [5], 80
    for take, (q, exponent) in zip(subset, SIGNATURE, strict=True):
        if take:
            for _ in range(exponent):
                roots = [r+i*step for r in roots for i in range(q)
                         if (bound-(r+i*step)**2) % (step*q//80) == 0]
                step *= q
    assert len(roots) == 1 << sum(subset)
    return roots, step


def witness(k, subset):
    bound = 8 << (2*k)
    radius = isqrt(bound-1)
    roots, step = root_classes(bound, subset)
    cofactor = step//80
    for r, sign in product(roots, (1, -1)):
        for x in range(radius-(radius-sign*r) % step, 0, -step):
            w = sign*x
            p, rem = divmod(bound-w*w, cofactor)
            assert not rem and p % 40 == 7 and w % 80 == 5
            if p >= 1 << 64:
                break
            if certify(p):
                return w, p
    return None


def witness_shell():
    assert all(certify(q) and q % 40 == 1 for q, _ in SIGNATURE)
    for k in range(47, 56, 2):
        found = {}
        for subset in product((1, 0), repeat=3):
            pair = witness(k, subset)
            if pair is None:
                break
            found[subset] = pair
        if len(found) == 8:
            for subset, (w, p) in found.items():
                n = (8 << (2*k))-w*w
                assert n == p*prod(q**e for bit, (q, e) in zip(subset, SIGNATURE) if bit)
                assert n % 5 in (2, 3) and ((w-5)//8) % 2 == 0
                count = 8*prod(comb(7+e, e) for bit, (_, e) in zip(subset, SIGNATURE) if bit)
                assert count//8 % 2 == (sum(subset) == 0)
                print(k, subset, w, p)
            return
    raise AssertionError("No common witness shell")


def periodic_controls():
    tested = 0
    for width in range(1, 5):
        # Exponents above four all have identical coefficients through degree four.
        for powers in combinations_with_replacement(range(1, 6), width):
            if powers[0] != 1:
                continue
            series = [1, 0, 0, 0, 0]
            for degree in powers:
                for j in range(degree, 5):
                    series[j] ^= series[j-degree]
            assert all(series[j] == 0 for j in (1, 2, 4)) == (powers == (1, 1, 2, 4))
            tested += 1
    print("Truncated local signatures", tested)


@cache
def sorted_divisors(n):
    return sorted(divisors(n))


def multisets(n, slots, least=1):
    if slots == 1:
        if n >= least:
            yield (n,)
        return
    for d in sorted_divisors(n):
        if d**slots > n:
            break
        if d >= least:
            for rest in multisets(n//d, slots-1, d):
                yield (d,)+rest


def surviving(n, stats):
    ordered = 0
    survivors = set()
    for values in multisets(n, 8):
        counts = Counter(values)
        orbit = factorial(8)//prod(factorial(m) for m in counts.values())
        ordered += orbit
        assert orbit % 8 == 0
        stats["multisets"] += 1
        if orbit % 16:
            assert sorted(bit for m in counts.values() for bit in (1, 2, 4) if m & bit) == [1, 1, 2, 4]
            survivors.add(values)
    assert ordered == prod(comb(7+e, 7) for _, e in factors(n))
    assert len(survivors) % 2 == ordered//8 % 2
    stats["surviving multisets"] += len(survivors)
    return survivors


def fixed_arrays(n, stats):
    fixed = set()
    for a in sorted_divisors(n):
        if a**4 > n:
            break
        if n % a**4:
            continue
        reduced = n//a**4
        for b in sorted_divisors(reduced):
            if b*b > reduced:
                break
            if reduced % (b*b):
                continue
            tail = reduced//(b*b)
            for c in sorted_divisors(tail):
                d = tail//c
                if c % 4 != b % 4:
                    continue
                assert c % 4 != d % 4
                values = (d, c, b, b, a, a, a, a)
                key = tuple(sorted(values))
                assert key not in fixed
                fixed.add(key)
                if n % 5 in (2, 3):
                    assert nonsquare_five(c) != nonsquare_five(d)
                    stats["five changes order"] += nonsquare_five(b) != nonsquare_five(c)
    return fixed


def ordered_tuples(n, entries):
    if entries == 1:
        yield (n,)
    else:
        for d in sorted_divisors(n):
            for rest in ordered_tuples(n//d, entries-1):
                yield (d,)+rest


def nonsquare_five(value):
    return value % 5 in (2, 3)


def barycenter(values, at_five):
    index = 0
    for v, factor in enumerate(values):
        marked = nonsquare_five(factor) if at_five else factor % 4 == 3
        if marked:
            index ^= v
    return index


def translation_check(n, expected, stats):
    centered = set()
    fixed = set()
    for array in ordered_tuples(n, 8):
        stats["ordered tuples"] += 1
        offset = barycenter(array, False)
        translated = tuple(array[v ^ offset] for v in range(8))
        assert barycenter(translated, False) == 0
        if n % 5 in (2, 3):
            assert barycenter(translated, True) == barycenter(array, True) ^ offset
        if offset == 0:
            centered.add(array)
            if all(array[v] == array[v ^ ((v >> source & 1) << target)]
                   for source, target in ((1, 0), (2, 1)) for v in range(8)):
                fixed.add(tuple(sorted(array)))
    assert len(centered)*8 == prod(comb(7+e, 7) for _, e in factors(n))
    assert fixed == expected and len(fixed) % 2 == len(centered) % 2
    stats["centered"] += len(centered)


def shells(k, stats):
    logs = log_table(k+1)
    totals = Counter()
    direct = Counter()
    unsigned = Counter()
    for w, n in raw_labels(2*k+1):
        expected = surviving(n, stats)
        fixed = fixed_arrays(n, stats)
        assert fixed == expected
        if k <= 5:
            translation_check(n, expected, stats)
        selected = n % 5 in (2, 3)
        stats["labels"] += 1
        stats["selector errors"] += not selected and len(fixed) % 2
        if not selected:
            continue
        stats["selected"] += 1
        stats["forbid merges"] += sum(len(set(key)) < 4 for key in fixed) % 2
        stats["drop fourth"] += sum(key.count(1) < 4 for key in fixed) % 2
        y = logs[w % (8 << k)]
        count = prod(comb(7+e, 7) for _, e in factors(n))
        for j in range(1, k+2):
            stride = 2 << j
            parent = y % (1 << (j-1))
            index = (w-pow(5, parent, 2*stride))//stride
            totals[j, parent] += (1-2*(index % 2))*8*len(fixed)
            direct[j, parent] += (1-2*(y//(1 << (j-1)) % 2))*count
            unsigned[j, parent] += 8*len(fixed)
    for j in range(1, k+2):
        for parent in range(1 << (j-1)):
            key = j, parent
            assert (totals[key]-direct[key]) % 16 == 0
            assert (unsigned[key]-direct[key]) % 16 == 0
            stats["parents"] += 1
            stats["sign changes mod 32"] += (unsigned[key]-totals[key]) % 32 != 0


if __name__ == "__main__":
    witness_shell()
    periodic_controls()
    for heights in (range(3, 7), range(7, 11)):
        totals = Counter()
        for height in heights:
            shells(height, totals)
        print(heights, dict(totals))
