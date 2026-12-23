"""Signed local equations for the exact prime product and a width test."""

from math import prod
from random import Random

from flint import ctx, fmpz, nmod_mat

from proth_divisor_order import M, Q, WIDTH, decode, family, full_count

K = Q**3


def arrow(n, x):
    residue = 3*x % n
    if residue > n//2:
        return n-residue, -1
    return residue, 1


def cycle_signs(n):
    """Integer control using cycles of the signed permutation on pairs."""
    seen = bytearray(n//2+1)
    signs = []
    for start in range(1, n//2+1):
        if seen[start]:
            continue
        x, sign, length = start, 1, 0
        while not seen[x]:
            seen[x] = 1
            x, step = arrow(n, x)
            sign *= step
            length += 1
        assert x == start
        signs.append((length, sign))
    return signs


def propagate(n, incoming):
    """Transport the value from 1 until its first return. Other cycles take zero."""
    values = [0]*(n//2+1)
    x, value = 1, incoming
    while True:
        values[x] = value
        x, sign = arrow(n, x)
        value *= sign
        if x == 1:
            break
    assert value == values[(n+1)//3]
    for i in range(1, n//2+1):
        j, sign = arrow(n, i)
        if j != 1:
            assert values[j] == sign*values[i]
    return values, incoming+(n//2)*(incoming-value)


def matrix(n, modulus):
    """Build I-P independently, using a signed centered remainder."""
    size = n//2
    a = nmod_mat(size, size, modulus)
    for i in range(size):
        a[i, i] = 1
        y = (3*(i+1)+size) % n-size
        row = abs(y)-1
        a[row, i] = (int(a[row, i])-(1 if y > 0 else -1)) % modulus
    return a


def direct_block(n, modulus):
    a = matrix(n, modulus)
    if modulus == 3:
        assert int(a.det()) == (2 if fmpz(n).is_prime() else 0)
    # Replacing row 1 fixes the boundary. Test all kernel freedoms on output.
    for i in range(n//2):
        a[0, i] = int(i == 0)
    output = (n+1)//3-1
    kernel, nullity = a.nullspace()
    assert all(kernel[output, i] == 0 for i in range(nullity))
    values, answer = propagate(n, 1)
    column = nmod_mat([[v % modulus] for v in values[1:]], modulus)
    rhs = a*column
    assert rhs[0, 0] == 1 and all(rhs[i, 0] == 0 for i in range(1, n//2))
    assert answer == (n if fmpz(n).is_prime() else 1)
    if not nullity:
        # The left solve for that output is the same sign vector up to global sign.
        target = nmod_mat([[int(i == output)] for i in range(n//2)], modulus)
        dual = a.transpose().solve(target)
        assert dual == column*int(column[output, 0])
    return nullity


def coupled(numbers, modulus):
    """Eliminate the whole chain, including a single final output variable."""
    size = sum(n//2 for n in numbers)
    a = nmod_mat(size+1, size+2, modulus)
    start = 0
    for n in numbers:
        block = matrix(n, modulus)
        for row in range(1, n//2):
            for col in range(n//2):
                if block[row, col]:
                    a[start+row, start+col] = block[row, col]
        end = start+n//2
        a[end, end] = 1
        a[end, start] = (-1-n//2) % modulus
        a[end, start+(n+1)//3-1] = n//2 % modulus
        start = end
    a[0, 0] = a[0, size+1] = 1
    reduced, rank = a.rref()
    index = rank-1
    assert all(reduced[index, i] == int(i == size) for i in range(size+1))
    answer = int(reduced[index, size+1])
    assert answer == prod(n for n in numbers if fmpz(n).is_prime()) % modulus
    return size+1-rank, answer


def small_controls():
    inputs = primes = singular = 0
    for m in range(4, 13, 2):
        for h in range(1, min(1 << m, 65), 6):
            n = 1+(h << m)
            truth = bool(fmpz(n).is_prime())
            cycles = cycle_signs(n)
            values, output = propagate(n, 1)
            assert truth == (cycles[0][1] == -1)
            assert truth == (output == n)
            assert prod(1-sign for _, sign in cycles) % 3 == (2 if truth else 0)
            assert all(values[x] in (-1, 0, 1) for x in range(1, n//2+1))
            if n <= 1300:
                dimension = direct_block(n, 3)
                assert direct_block(n, Q) == dimension
                singular += dimension > 0
            inputs += 1
            primes += truth
    print("direct cases, primes, blocks with free entries", inputs, primes, singular)
    assert singular > 0
    tests = [(17, 113, 209), (65, 449, 833), (833, 65), (113, 17), (209, 17, 113)]
    for numbers in tests:
        modular = [coupled(numbers, r) for r in (3, 101, Q)]
        value = 1
        for n in numbers:
            _, value = propagate(n, value)
            value %= K
        assert value == prod(n for n in numbers if fmpz(n).is_prime()) % K
        assert len({d for d, _ in modular}) == 1
        print("coupled", numbers, "free variables", modular[0][0], "output", value)


def offsets(positions, radix):
    points = [0]
    for i in positions:
        points = [x+j*radix**i for x in points for j in range(radix)]
    return points


def width_controls():
    for p in (257, 3329, 13313, 151553, 790529):
        assert fmpz(p).is_prime()
        values, output = propagate(p, 1)
        assert output == p
        for radix in (2, 3):
            digits = 0
            while radix**(digits+1) <= p//2:
                digits += 1
            orders = [list(range(digits)), sorted(range(digits), key=lambda i: i % 2)]
            ranks = []
            for order in orders:
                cut = digits//2
                rows, columns = offsets(order[:cut], radix), offsets(order[cut:], radix)
                entries = [[values[i+j] % 3 for j in columns] for i in rows]
                rank = nmod_mat(entries, 3).rank()
                assert rank <= len(rows)
                ranks.append(rank)
            print("p, radix, shape, contiguous/alternating rank",
                  p, radix, (len(rows), len(columns)), ranks)


def large_bounds():
    # Strictly round up exponents in the fourth moment, including the box ratio.
    min_bits = 332_192_808
    assert M+prod(family()).bit_length() < 332_200_000
    assert 3+2*(1+332_200_000*7//10) < 2**29
    rows, shifts, k = 40_000_000, 42_000_000, 2**19
    # 12*3*48 < 2^11, p/|C| < 2^(rows+shifts+7).
    diagonal = rows-shifts+11
    singleton = rows+shifts+7+23+30*(4*k)-min_bits//2
    assert max(diagonal, singleton) < -1_000_001
    assert Q < 2**28 and 4*(3225+56) < 1_000_000
    # A relation with <= k entries is impossible, so sums of k/2 rows differ.
    log2_vectors = (rows-18)*(k//2)
    assert 3**5 < 2**8
    assert log2_vectors*5 > 6_500_000_000_000*8
    assert log2_vectors > 370_000_000_000*28
    print("fourth-moment upper exponents, log2 vectors", diagonal, singleton, log2_vectors)
    rows, shifts, k = 1_000_000, 10_000_000, 2
    diagonal = rows-shifts+11
    singleton = rows+shifts+7+23+30*(4*k)-min_bits//2
    assert max(diagonal, singleton)+1 < -4*2_200_000
    assert rows+2-2_200_000 < -3225-4


def planted():
    """Only the last signed coordinate is planted, never a full-size prime test."""
    factors = family()
    rng = Random(90173)
    b = pow(2, M, K)
    for size in (0, 1, 2, 3, 7, 67, 256):
        labels = sorted(rng.sample(range(1 << WIDTH), size))
        negatives = set(labels)
        positions = sorted(negatives | set(rng.sample(range(1 << WIDTH), 120)))
        u = 1
        for j in positions:
            v = -u if j in negatives else u
            half = pow(2, M-1, K)*pow(1+Q, j, K) % K
            u = (u+half*(u-v)) % K
        expected = prod(1+b*prod(p for i, p in enumerate(factors) if j >> i & 1)
                        for j in labels) % K
        assert u == expected and full_count(u) == size
        if size <= 2:
            assert decode(u, M, Q, 1+Q, WIDTH) == labels
    print("full-size synthetic products checked", 7)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    ctx.threads = 1
    small_controls()
    width_controls()
    large_bounds()
    planted()
