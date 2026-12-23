"""Direct ordinary-parity transformations and their binary modular expansion."""

from collections import Counter
from math import isqrt


def divisor_lists(bound):
    terms = [[] for _ in range(bound+1)]
    for d in range(1, bound+1, 2):
        for multiple in range(d, bound+1, d):
            terms[multiple].append(d)
    return terms


def direct_terms(m, divisors):
    traces = Counter()
    for x in range(1, isqrt(8*m-1)+1, 2):
        label = 8*m-x*x
        for r in divisors[label]:
            if r*r < label:
                traces[x] += 1
    return traces


def transformed(m, divisors):
    """Partition into fixed traces, the a=0 boundary and two-point orbits."""
    fixed = []
    boundary = []
    pairs = []
    maximum = isqrt((m-1)//2)
    if 2*isqrt(m//2)**2 == m:
        boundary = list(range(1, 4*isqrt(m//2), 2))
    for j in range(-maximum, maximum+1):
        value = m-2*j*j
        for d in divisors[value]:
            a = value//d
            if 2*a+j <= maximum:
                continue
            b = a+j
            c = d-2*a-4*j
            x = 2*a+c
            assert b > 0 and m == 2*b*b+a*c and abs(2*a-c) < 4*b
            if 2*a*a < m:
                if 2*b*b < m:
                    pairs.append((abs(x), abs(x-4*b-2*a)))
            elif j < 0:
                pairs.append((abs(x), abs(x+8*j)))
            elif j == 0:
                fixed.append(abs(x))
    return fixed, boundary, pairs


def signed(x):
    return x if x % 4 == 1 else -x


def masked_series(m):
    """Compute A/L by multiplying A by L, L^2, L^4, ... to this precision."""
    mask = (1 << (m+1))-1
    series = 0
    for d in range(1, isqrt(2*m)+1, 2):
        for k in range((d+1)//2, m//d+1):
            series ^= 1 << (d*k)
    stride = 1
    while stride <= m:
        new = 0
        for j in range(isqrt(2*m//stride)+1):
            new ^= series << (stride*j*(j+1)//2)
        series = new & mask
        stride *= 2
    return series


def compare_parents(n, divisors):
    m = 1 << (n-1)
    direct = direct_terms(m, divisors)
    fixed, boundary, pairs = transformed(m, divisors)
    assert fixed == [1] and not boundary
    series = masked_series(m)
    counts = Counter()
    for depth in range(n-1):
        modulus = 4 << depth
        mask = Counter()
        expected = Counter()
        extracted = Counter()
        for x, multiplicity in direct.items():
            expected[signed(x) % modulus] += multiplicity
            extracted[signed(x) % modulus] ^= series >> (m-(x*x-1)//8) & 1
        mask[1] = 1
        for x, y in pairs:
            left = signed(x) % modulus
            right = signed(y) % modulus
            counts["pair visits"] += 1
            if left == right:
                counts["cancelled"] += 1
            else:
                mask[left] += 1
                mask[right] += 1
        for address, total in expected.items():
            assert mask[address] % 2 == total % 2 == extracted[address]
            counts["comparisons"] += 1
            counts["ones"] += total % 2
            counts["fixed only errors"] += (address == 1) != bool(total % 2)
    return counts


def binary_quotient(series, delta, bound):
    """Recover X-coordinates in F_2[[X]] for X=Delta(q), by triangularity."""
    mask = (1 << (bound+1))-1
    shifts = list(odd_squares(bound))
    power = 1
    coordinates = 0
    for i in range(1, bound+1):
        next_power = 0
        for shift in shifts:
            next_power ^= power << shift
        power = next_power & mask
        if i == 1:
            assert power == delta
        if series >> i & 1:
            coordinates |= 1 << i
            series ^= power
    assert series == 0
    return coordinates


def odd_squares(bound):
    return (d*d for d in range(1, isqrt(bound)+1, 2))


def words(bound, divisors):
    # Shift H and Delta into the variable q^8 before multiplying.
    marks = 0
    for m in range(1, bound+1):
        count = len(divisors[8*m-1])
        assert count % 2 == 0
        marks |= (count//2 % 2) << m
    product = 0
    for square in odd_squares(8*bound):
        product ^= marks << ((square-1)//8)
    lambert = 0
    for d in range(1, isqrt(2*bound)+1, 2):
        for exponent in range(d*(d+1)//2, bound+1, d):
            lambert ^= 1 << exponent
    assert product & ((1 << (bound+1))-1) == lambert
    delta = sum(1 << s for s in odd_squares(bound))
    coordinates = binary_quotient(lambert, delta, bound)
    stats = Counter()
    for r in range(bound.bit_length()):
        stride = 1 << r
        edge = 2*stride+1
        first = first_square_only = None
        for j in range(1, bound//stride+1):
            value = lambert >> (j*stride) & 1
            if first_square_only is None and value != (isqrt(j)**2 == j):
                first_square_only = j
            odd = j//(j & -j)
            expected = isqrt(odd)**2 == odd
            if first is None and value != expected:
                first = j
            if j <= edge:
                expected_coordinate = (j & (j-1) == 0) ^ (j == edge)
                assert (coordinates >> (j*stride) & 1) == expected_coordinate
                stats["coordinate checks"] += 1
            stats["series checks"] += 1
        assert first_square_only == (2 if 2*stride <= bound else None)
        assert first == (edge if stride*edge <= bound else None)
        stats["attained orders"] += first is not None
    print("Bound, ones in A and X expansion", bound,
          lambert.bit_count(), coordinates.bit_count(), dict(stats))


if __name__ == "__main__":
    divisors = divisor_lists(8*4096)
    for bound in (1024, 4096):
        words(bound, divisors)
    for lower, upper in ((1, 128), (129, 512)):
        counts = Counter()
        for m in range(lower, upper+1):
            direct = direct_terms(m, divisors)
            fixed, boundary, pairs = transformed(m, divisors)
            actual = Counter(fixed+boundary)
            for x, y in pairs:
                actual.update((x, y))
            assert actual == direct
            assert sorted(fixed) == [d for d in divisors[m] if d*d < 2*m]
            counts["fixed"] += len(fixed)
            counts["boundary"] += len(boundary)
            counts["pairs"] += len(pairs)
            counts["terms"] += sum(direct.values())
        print("Range", lower, upper, dict(counts))
    total = Counter()
    for n in (3, 5, 7, 9, 11):
        current = compare_parents(n, divisors)
        print("Height", n, dict(current))
        total.update(current)
    print("All parents", dict(total))
    assert total["fixed only errors"] and total["cancelled"]
