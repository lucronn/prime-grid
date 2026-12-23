"""One fixed prefix function and its exact low-address folds."""

from itertools import combinations

from gfn_theta_interval_sum import normalized, low
from gfn_theta_line import COUNT, FIRST, STEP


def prefix_descent(positions, marks):
    current = positions
    total = 0
    while len(current) > 1:
        mid = len(current)//2
        left, right = current[:mid], current[mid:]
        assert (marks & ((1 << current[0])-1)).bit_count() % 2 == 0
        end = left[-1]+1
        total += end
        hit = (marks & ((1 << end)-1)).bit_count() % 2
        current = left if hit else right
    return current[0], total


def check_paths():
    tested = nonmonotone = 0
    for depth, width in ((2, 7), (3, 10)):
        for positions in combinations(range(width), 2**depth):
            for mask in range(2**len(positions)):
                marks = sum(1 << i for j, i in enumerate(positions) if mask >> j & 1)
                found, cost = prefix_descent(positions, marks)
                assert cost <= depth*width-(2**depth-1)
                left, right = 0, len(positions)
                while left+1 < right:
                    mid = (left+right)//2
                    if (mask >> left & ((1 << (mid-left))-1)).bit_count() % 2:
                        right = mid
                    else:
                        left = mid
                assert found == positions[left]
                tested += 1
                nonmonotone += mask.bit_count() >= 2
    print("Prefix descents, nonmonotone", tested, nonmonotone)


def center(bits):
    modulus = 2 << bits
    return -FIRST*pow(STEP//2, -1, modulus) % modulus


def address(index, bits):
    return normalized(FIRST+STEP*index, 22, 1 << bits)


def lift(value, bits):
    # Each previous even representative has exactly one good lift.
    i = 0
    for r in range(1, bits+1):
        if address(i, r) != value % (1 << r):
            i += 1 << r
    assert address(i, bits) == value
    return i, (center(bits)-i) % (2 << bits)


def multiplicity(end, bits, value):
    modulus = 2 << bits
    return sum((end+modulus-1-i)//modulus for i in lift(value, bits))


def pairs(end, bits):
    # Index interval shorter than the period. Count opposite pairs in it.
    period = 2 << bits
    assert end <= period
    total = 0
    for s in range(center(bits), 2*end-2, period):
        lo = max(0, s-end+1)
        total += max(0, (s+1)//2-lo)
    return total


def controls():
    checks = 0
    for bits in range(1, 8):
        period = 2 << bits
        for end in (period//3, period-1, period, 3*period+5):
            counts = [0]*(1 << bits)
            for i in range(end):
                counts[address(i, bits)] += 1
            for value, amount in enumerate(counts):
                assert amount == multiplicity(end, bits, value)
                checks += 1
            if end <= period:
                assert end-sum(c > 0 for c in counts) == pairs(end, bits)
    print("Small prefix counts", checks)
    for end, survivors, bits in ((COUNT, 4203106, 23), (5498435, 2**22, 23),
                                  (2748125, 2**21, 22)):
        distinct = end-pairs(end, bits-1)
        assert distinct < survivors and pairs(end, bits) == 0
        v = (low(end)+low(FIRST+(STEP//2)*(end-1)))//2-1
        print("Raw, bits, prior center, prior classes, forced pairs, order",
              end, bits, center(bits-1), distinct, survivors-distinct, v)
        for i in (0, 1, end//2, end-2, end-1):
            assert multiplicity(end, bits, address(i, bits)) == 1
    a = (center(23)+1)//2-(1 << 23)
    assert center(23) == 14538129 and a <= 0 and a+2**23 >= COUNT
    for i in (a, a+1, 0, COUNT-1, a+2**23-1):
        candidates = [a+(j-a) % 2**24 for j in lift(address(i, 23), 23)]
        assert [j for j in candidates if j < a+2**23] == [i]
    print("Bijection", a, a+2**23-1)
    print("Prefix-only visits", 22*5498435-(2**22-1))


if __name__ == "__main__":
    check_paths()
    controls()
