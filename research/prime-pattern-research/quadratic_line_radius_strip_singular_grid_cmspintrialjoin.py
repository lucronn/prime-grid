"""Full signed-label trial corrections, primitive CRT involutions and small controls."""

from collections import Counter, defaultdict
from functools import cache
from itertools import product
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinjoin import raw_labels, spin


TRIAL = (7, 17, 23, 31, 41)
MASKS = range(1 << len(TRIAL))


@cache
def divisor_sum(x):
    a = isqrt(x)
    return 2*sum(x//j for j in range(1, a+1)) - a*a


def no_five(x):
    return divisor_sum(x) - 2*divisor_sum(x//5) + divisor_sum(x//25)


def class_bound(x):
    return no_five(x) - no_five(x//4) - no_five(x//9) + no_five(x//36)


def production():
    n = 332981293
    assert n == 43*1429*5419
    for ell in (43, 1429, 5419):
        assert all(ell % j for j in range(2, isqrt(ell)+1))
        assert ell % 8 in (3, 5) and n//ell >= 61447
        # U_ell(x,Q) in the ring with Q^2=0, without any large power.
        for x in (1, -1):
            a, b, c, d = 0, 0, 1, 0
            for _ in range(1, ell):
                a, b, c, d = c, d, x*c, x*d-a
            assert (c, d) == (1, 2-ell)
    for bits in (52, 53):
        x = isqrt((1 << bits)//3)
        assert (class_bound(x) < n) == (bits == 52)
        print("Cutoff", bits, "largest leading coefficient", x, "upper", class_bound(x))


def profiles(k, stats):
    ordinary = Counter()
    primitive = defaultdict(dict)
    for word in product((1, -1), repeat=k):
        t, z, b = spin(word, False)
        ordinary[z] += 1
        stats["words"] += 1
        if gcd(t, b) != 1:
            continue
        n = (8 << (2*k)) - z*z
        root = 2*t*pow(b, -1, n) % n
        assert (root*root+10) % n == 0
        key = min(root, n-root)
        assert key not in primitive[z]
        primitive[z][key] = word[-1]
        stats["primitive words"] += 1
    return ordinary, primitive


def check_flips(n, roots, stats):
    mask = 0
    single = False
    maps = []
    for j, p in enumerate(TRIAL):
        if n % p:
            continue
        mask |= 1 << j
        other = n
        while other % p == 0:
            other //= p
        modulus = n//other
        factor = (1 - 2*other*pow(other, -1, modulus)) % n
        assert (factor+1) % modulus == 0 and (factor-1) % other == 0
        single |= other == 1
        images = {}
        for root in roots:
            x = factor*root % n
            y = min(x, n-x)
            assert y in roots and (root == y) == (other == 1)
            images[root] = y
            stats["root flips"] += 1
        for root in roots:
            assert images[images[root]] == root
            for prior in maps:
                assert images[prior[root]] == prior[images[root]]
                stats["commuting"] += 1
        maps.append(images)
    return mask, single


def all_trials(counts, correction, stats):
    # Index by exact hit pattern, then sum over supersets for intersections.
    joint = counts.copy()
    for j in range(len(TRIAL)):
        bit = 1 << j
        for mask in MASKS:
            if not mask & bit:
                joint[mask] += joint[mask | bit]
    for selected in MASKS:
        direct = sum(c for h, c in enumerate(counts) if not h & selected)
        expected = joint[0] - sum(c for j, c in enumerate(correction) if selected & (1 << j))
        assert (direct-expected) % 2 == 0
        excluded = sum((-1)**d.bit_count()*joint[d] for d in MASKS if d & selected == d)
        assert direct == excluded
        stats["subset checks"] += 1
    for d, count in enumerate(joint):
        if d:
            assert count % (1 << (d.bit_count()-1)) == 0


def check(heights):
    stats = Counter()
    examples = {}
    for k in heights:
        ordinary, primitive = profiles(k, stats)
        groups = defaultdict(lambda: ([0]*len(MASKS), [0]*len(TRIAL)))
        for z, n in raw_labels(2*k+1):
            roots = primitive[z]
            mask, single = check_flips(n, roots, stats)
            odd = single and n % 5 in (2, 3)
            if mask:
                assert len(roots) % 2 == odd
                stats["trial labels"] += 1
                stats["single corrections"] += odd
                stats["proper powers"] += odd and n not in TRIAL
                if not single:
                    if ordinary[z] % 2:
                        examples.setdefault("ordinary", (k, z, n, ordinary[z]))
                    if len(roots) % 4:
                        examples.setdefault("mod four", (k, z, n, len(roots)))
                    if sum(sign == 1 for sign in roots.values()) % 2:
                        examples.setdefault("fixed suffix", (k, z, n, sorted(roots.items())))
            for m in range(2, 7):
                counts, correction = groups[m, z % (4 << m)]
                counts[mask] += len(roots)
                if odd:
                    correction[mask.bit_length()-1] += 1
            stats["labels"] += 1
        for counts, correction in groups.values():
            all_trials(counts, correction, stats)
            stats["low cells"] += 1
    assert len(examples) == 3
    print("Heights", heights, dict(stats))
    print("Controls", examples)


if __name__ == "__main__":
    production()
    check(range(3, 9))
    check(range(9, 13))
