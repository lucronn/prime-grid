"""Short powers of signed products of Mersenne shifts."""

from collections import defaultdict
from functools import cache
from itertools import combinations, product
from math import gcd, isqrt


def max_minor(m):
    return isqrt(2*m**(2*m))


def threshold(m, s):
    return (2*m+2)*(s*m)*max_minor(m)*s**(2*m)


def constants():
    minimum = 332_192_807
    for m in range(1, 6):
        s = 1
        while threshold(m, s+1) < minimum:
            s += 1
        assert threshold(m, s) < minimum <= threshold(m, s+1)
        print("m, minor constant, s, threshold, next",
              m, max_minor(m), s, threshold(m, s), threshold(m, s+1))


def corners(m):
    # Check all full-size determinants at corners of the two normalized boxes.
    zero = (0,)*m
    boxes = []
    for v in product((0, 1), repeat=m):
        boxes.extend([v+zero+(0,), zero+v+(1,)])
    rows = sorted({tuple(b-a for a, b in zip(u, v))
                   for u in boxes for v in boxes if u < v})
    size = 2*m+1

    @cache
    def subdet(indices):
        if not indices:
            return 1
        col = size-len(indices)
        total = 0
        for i, row in enumerate(indices):
            entry = rows[row][col]
            if entry:
                tail = indices[:i]+indices[i+1:]
                total += (-1 if i%2 else 1)*entry*subdet(tail)
        return total

    count = maximum = 0
    for indices in combinations(range(len(rows)), size):
        maximum = max(maximum, abs(subdet(indices)))
        count += 1
    subdet.cache_clear()
    assert maximum <= max_minor(m)
    print("corner determinants, maximum", count, maximum)


def canonical(x, modulus):
    """Smallest signed binary rotation of a nonzero p-bit residue."""
    y = x
    best = min(x, modulus-x)
    while True:
        y *= 2
        if y > modulus:
            y -= modulus
        if y == x:
            return best
        best = min(best, y, modulus-y)


def check():
    pairs = guaranteed = matches = informative = 0
    failures = set()
    for p in range(5, 128, 2):
        if any(p%a == 0 for a in range(2, isqrt(p)+1)):
            continue
        modulus = (1 << p)-1
        r = (modulus-1)//p
        shifts = [(1 << d)-1 for d in range(1, (p+1)//2)]
        for s in range(2, 33):
            if s%p == 0:
                continue
            within_bound = threshold(1, s) < p
            size = len(shifts)*(len(shifts)-1)//2
            pairs += size
            if within_bound:
                guaranteed += size
            classes = defaultdict(list)
            for a in shifts:
                key = canonical(pow(a, s, modulus), modulus)
                for b in classes[key]:
                    matches += 1
                    ratio = a*pow(b, -1, modulus) % modulus
                    image = pow(ratio, s, modulus)
                    word = image if image.bit_count() == 1 else modulus-image
                    assert word.bit_count() == 1
                    t = word.bit_length()-1
                    rotation = t*pow(s, -1, p) % p
                    normalized = ratio*pow(2, -rotation, modulus) % modulus
                    assert pow(normalized, 2*s, modulus) == 1
                    if within_bound:
                        assert normalized in (1, modulus-1)
                    predicted = pow(2, rotation*r, modulus)
                    actual = pow(ratio, r, modulus)
                    if predicted != actual:
                        informative += 1
                        failures.add(p)
                        assert pow(normalized, r % (2*s), modulus) != 1
                        assert any(1 < gcd(pow(normalized, k, modulus)-1, modulus) < modulus
                                   for k in range(1, 2*s+1) if (2*s)%k == 0)
                classes[key].append(a)
    print("pairs, within bound, torsion, mismatches, exponents",
          pairs, guaranteed, matches, informative, sorted(failures))


def example():
    p = 11
    modulus = (1 << p)-1
    r = (modulus-1)//p
    ratio = 31*pow(3, -1, modulus) % modulus
    assert pow(ratio, 4, modulus) == 4
    local = []
    for ell in (23, 89):
        logs = {pow(2, j, ell): j for j in range(p)}
        local.append(logs[pow(ratio, (ell-1)//p, ell)])
    assert sum(local) % p == 5
    actual = pow(4, r//4, modulus)*pow(ratio, r%4, modulus) % modulus
    assert actual == pow(ratio, r, modulus) == 1481
    normalized = ratio*pow(2, -6, modulus) % modulus
    assert pow(normalized, 2, modulus) == 622
    assert gcd(normalized**2-1, modulus) == 23
    print("p=11, ratio, local phases, predicted, actual", ratio, local, 32, actual)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    example()
    constants()
    corners(1)
    corners(2)
    check()
