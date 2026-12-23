"""Parity of primitive corrections, by words and by a signed progression sieve."""

from collections import Counter, defaultdict
from itertools import combinations, product
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinjoin import spin
from quadratic_line_radius_strip_singular_grid_cmspinrough import labelled
from quadratic_line_radius_strip_singular_grid_cmspintail import divisors, factors
from quadratic_line_radius_strip_singular_grid_tree_check import square_roots


def residue_test(k, ell, stats, strict):
    height = 2*k+3
    step = 1 << ell
    radius = isqrt((1 << height)-1)
    seen = {}
    for j in range(-((radius+1)//step), (radius-1)//step+1):
        z = 1+j*step
        norm = (1 << height)-z*z
        assert norm > 0
        for d in range(1, 512, 2):
            n, rem = divmod(norm, d*d)
            if rem:
                continue
            key = n % (2*step)
            first = seen.setdefault(key, d)
            if strict:
                assert first == d
                stats["admissible reduced records"] += 1
                stats["nontrivial divisors"] += d > 1
            elif first != d:
                stats["short collisions"] += 1
                if "example" not in stats:
                    print("Short fold K, ell, z, distinct divisors", k, ell, z, first, d)
                    stats["example"] = 1


def coefficient_set(n, support, stats):
    odd = []
    squares = [1]
    for p in support:
        e = 0
        while n % p == 0:
            n //= p
            e += 1
        if e % 2:
            odd.append((p, e))
        elif e > 0:
            squares += [d*p for d in squares]
    assert n == 1
    if len(odd) != 1:
        return set()
    p, exponent = odd[0]
    unit = p if exponent % 4 == 3 else 1
    keep = {unit*d for d in squares}
    if unit != 1:
        stats["wrong exponent support"] += 1
    if len(squares) > 1:
        base = squares[1]
        mate = {d//base if d % base == 0 else d*base for d in keep}
        assert mate == keep
        stats["paired labels"] += 1
        stats["toggle pairs"] += len(keep)//2
    return keep


def word_checks(k, roots, stats):
    bits = defaultdict(set)
    primitive = Counter()
    for row in product((1, -1), repeat=k):
        t, z, b = spin(row, False)
        c = gcd(t, b)
        bits[z].symmetric_difference_update(
            d for d in divisors(c) if all(e == 1 for _, e in factors(d))
        )
        primitive[z] += c == 1
        stats["words"] += 1
    groups = defaultdict(list)
    for z, count, first, prime in labelled(k, roots):
        norm = (8 << (2*k))-z*z
        assert primitive[z] == count
        if norm % 5 not in (2, 3):
            assert not bits[z]
            continue
        actual = bits[z]
        support = {first, *(p for p, _ in factors(norm//first))}
        assert actual == coefficient_set(norm, support, stats)
        assert len(actual) % 2 == count % 2
        stats["admitted labels"] += 1
        stats["powers"] += count % 2 and not prime
        for lag in (1, 2, 3):
            shift = 1 << (k-lag-1)
            groups[lag, z % shift].append((z, norm, actual, count))
    for (lag, _), labels in groups.items():
        total = Counter()
        for _, _, actual, _ in labels:
            total.update(actual)
        assert sum(total.values()) % 2 == sum(row[3] for row in labels) % 2
        stats["windows"] += 1
        stats["ordinary mismatches"] += sum(total.values()) % 2 != total[1] % 2
        stats["repeated odd d"] += sum(d > 1 and v >= 2 for d, v in total.items())
        stride = 1 << (k-lag-1)
        bound = 1 << (2*lag+7)
        for (x, a, _, _), (y, b, _, _) in combinations(labels, 2):
            common = gcd(a, b)
            if common == 1:
                continue
            gap = abs(x-y)//stride
            assert 0 < gap*gap < bound
            assert gap*(bound-gap*gap) % common == 0
            assert common*common*27 <= 4*bound**3
            stats["shared factors"] += 1
            same = gcd(common, gap)
            other = common//same
            assert gcd(same, other) == 1 and (bound-gap*gap) % other == 0
            stats["same root"] += other == 1
            stats["opposite root"] += same == 1
            stats["mixed CRT"] += same > 1 and other > 1


def production():
    k = 166490646
    height = 2*k+3
    ell = (3*height+16)//7
    assert 7*ell >= 3*height+10 > 7*(ell-1)
    for width in (2753536, 1180672):
        assert ell <= k-width-1 and 3*(k-width-1) > height
    for lag in (20, 21, 22):
        bound = 1 << (2*lag+7)
        assert 4*bound**3 < 27*(1 << 152)
    print("Production ell and reduced residue bits", ell, ell+1)


if __name__ == "__main__":
    roots = square_roots(isqrt(8 << 24))
    for first, last in ((5, 8), (9, 12)):
        stats = Counter()
        for k in range(first, last+1):
            word_checks(k, roots, stats)
            residue_test(k, 2, stats, False)
        print("K", first, last, dict(stats))
    stats = Counter()
    for k in range(12, 41):
        residue_test(k, (3*(2*k+3)+16)//7, stats, True)
    print("Dyadic proof range", dict(stats))
    production()
