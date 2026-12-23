"""Exact small checks for signs on scalar orbits and for the short trace obstruction."""
from collections import Counter
from itertools import combinations_with_replacement, product
from math import gcd, isqrt, prod
from time import process_time


def jacobi(a, n):
    sign = 1
    while a:
        while a % 2 == 0:
            if n % 8 in (3, 5):
                sign = -sign
            a //= 2
        if a % 4 == n % 4 == 3:
            sign = -sign
        a, n = n % a, a
    assert n == 1
    return sign


def cycles(permutation):
    lengths = []
    seen = bytearray(len(permutation))
    for start in range(len(permutation)):
        if seen[start]:
            continue
        i = start
        length = 0
        while not seen[i]:
            seen[i] = 1
            length += 1
            i = permutation[i]
        assert i == start
        lengths.append(length)
    return lengths


def orbit_table(size, generators):
    """Build actual orbits by breadth-first search in the directed action graph."""
    owners = [-1] * size
    representatives = []
    for start in range(size):
        if owners[start] != -1:
            continue
        group = len(representatives)
        representatives.append(start)
        owners[start] = group
        queue = [start]
        for i in queue:
            for action in generators:
                j = action[i]
                if owners[j] == -1:
                    owners[j] = group
                    queue.append(j)
                else:
                    assert owners[j] == group
    return representatives, owners


def quotient_cycles(action, table):
    representatives, owners = table
    return cycles([owners[action[i]] for i in representatives])


def exhaustive(moduli):
    """Every coordinatewise multiplier and every pair of generators, repeats allowed."""
    points = list(product(*(range(n) for n in moduli)))
    address = {point: i for i, point in enumerate(points)}
    units = [tuple(a for a in range(1, n) if gcd(a, n) == 1) for n in moduli]
    actions = []
    for unit in product(*units):
        values = [address[tuple(x*a % n for x, a, n in zip(point, unit, moduli))]
                  for point in points]
        symbol = prod(jacobi(a, n) for a, n in zip(unit, moduli))
        actions.append((values, symbol))

    counts = Counter()
    for (f, s), (g, t) in combinations_with_replacement(actions, 2):
        table = orbit_table(len(points), (f, g))
        for action, b in actions:
            lengths = quotient_cycles(action, table)
            sign = (-1)**(len(table[0]) - len(lengths))
            assert sign == (b if s == t == 1 else 1)
            counts[sign] += 1
    return counts


def packed_controls():
    """Cycle orders, quarter turns and unit-only signs on small square-plus-one labels."""
    controls = primes = false_long = failures_at_four = 0
    for k in range(4, 17, 2):
        q = 1 << k
        for odd in range(1, 101, 2):
            if odd % 3 == 0:
                continue
            y = odd << (k//2)
            n = 1 + y*y
            if n > 40_001:
                break
            divisors = [d for d in range(2, isqrt(n)+1) if n % d == 0]
            if any(d % q == 1 or (n//d) % q == 1 for d in divisors):
                continue
            prime = not divisors
            a = [3*i % n for i in range(n)]
            quarter = [y*i % n for i in range(n)]
            lengths = cycles(a)[1:]  # Remove the zero fixed point.
            assert (sum(d % q == 0 for d in lengths) % 2) == prime
            assert all((d % q == 0) == prime for d in lengths)
            assert (-1)**(n-1-len(lengths)) == -1
            table = orbit_table(n, [quarter])
            assert len(table[0]) == 1 + (n-1)//4
            folded = quotient_cycles(a, table)[1:]
            assert (-1)**((n-1)//4-len(folded)) == -1
            folded_long = sum(d % (q//4) == 0 for d in folded)
            if k > 4:
                assert folded_long % 2 == prime
                false_long += int(not prime and folded_long > 0)
            else:
                failures_at_four += int(folded_long % 2 != prime)
            units = {x for x in range(1, n) if gcd(x, n) == 1}
            sign = (-1)**sum(x in units and 3*x % n > n//2 for x in range(1, n//2+1))
            assert (sign == -1) == prime
            controls += 1
            primes += prime
            if n in (17, 65, 785, 40_001):
                print("n, full and folded cycle multiplicities, unit sign",
                      n, Counter(lengths), Counter(folded), sign)
            if n == 40_001:
                assert folded_long == 14
    assert failures_at_four and false_long
    print("Small labels, primes, false long above k=4, failures at k=4",
          controls, primes, false_long, failures_at_four)


def block_action(lengths, a, b):
    """Power a of the successor and b of the quarter turn on each block."""
    out = []
    for d in lengths:
        start = len(out)
        out.extend(start + (j+a+b*(d//4)) % d for j in range(d))
    return out


def exterior_prefix(action, degree):
    """Coefficients of det(I + z A) by independent cycle multiplication."""
    values = [1] + [0]*degree
    for length in cycles(action):
        factor = 1 if length % 2 else -1
        for i in range(degree, length-1, -1):
            values[i] += factor * values[i-length]
    return values


def trace_controls():
    count = 0
    for n in (64, 128, 256, 576):
        left, right = (n,), (n//2, n//4, n//4)
        for a in range(-n//16+1, n//16):
            for b in range(4):
                degree = (n-1)//(16*abs(a)) if a else n
                x = block_action(left, a, b)
                y = block_action(right, a, b)
                assert exterior_prefix(x, degree) == exterior_prefix(y, degree)
                count += degree
        # At the first excluded step one of the short blocks becomes stationary.
        x = block_action(left, n//16, -1)
        y = block_action(right, n//16, -1)
        assert exterior_prefix(x, 1)[1] == 0 and exterior_prefix(y, 1)[1] == n//2
    print("Matched positive-degree exterior traces and boundary separations", count, 4)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to check this replay")
    start = process_time()
    rings = Counter()
    for n in range(3, 46, 2):
        rings.update(exhaustive((n,)))
    print("Single-ring signs", rings)
    products = Counter()
    for moduli in ((3, 3), (3, 5), (5, 5), (3, 9), (3, 3, 5), (9, 15)):
        products.update(exhaustive(moduli))
    print("Product-ring signs", products)
    packed_controls()
    trace_controls()
    print("CPU seconds", process_time()-start)
