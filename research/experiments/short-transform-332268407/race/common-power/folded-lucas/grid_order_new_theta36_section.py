"""Low sections of the two unary factors on the weighted circle lines."""
from math import isqrt
from time import process_time

from flint import ctx, fmpz

from grid_order_new_theta36_circle import FIELD, LENGTH, N, ORDER, U, W
from grid_order_new_theta36_line import BITS, LEAVES
from grid_parallel_sqjointcmread import euler


def bounds():
    assert 2*LENGTH < ORDER and U**(2*LENGTH) != 1
    assert W//6 > 2**20
    assert 2*55_366_090+5 < (BITS-1)*LEAVES+20
    cut = 166_096_345
    assert 2*cut+5+5 < N
    assert 2*32*24 < 2**(N-2*cut-109)
    print("All draws and high probability cut bits", 55_366_090, cut)


def unary(limit):
    left = [(x*x-1)//24 for x in range(1, isqrt(24*limit+1)+1, 2) if x % 3]
    right = [(y*y-1)//2 for y in range(1, isqrt(2*limit+1)+1, 2)]
    return left, right


def binary_rank(words):
    pivots = {}
    for word in words:
        while word:
            top = word.bit_length()
            if top not in pivots:
                pivots[top] = word
                break
            word ^= pivots[top]
    return len(pivots)


def products(size):
    columns = 4*size*size
    left, right = unary(size*columns-1)
    words = [0]*size
    for b in right:
        words[b % size] |= 1 << (b//size)
    matrix = [0]*(size*size//4)
    for a in left:
        for residue in range(0, size, 4):
            idx = (a % size)*(size//4)+residue//4
            matrix[idx] ^= words[residue] << (a//size)
    mask = (1 << columns)-1
    rank = binary_rank((w << j) & mask for w in matrix for j in range(3))
    assert rank == 3*len(matrix)
    print("Section modulus, products, rank with 3 shifts", size, len(matrix), rank)


def field_rank(rows):
    pivots = {}
    for row in rows:
        for j in range(len(row)):
            if row[j].is_zero():
                continue
            if j not in pivots:
                scale = row[j].inverse()
                pivots[j] = [x*scale for x in row]
                break
            scale = row[j]
            row = [x-scale*y for x, y in zip(row, pivots[j], strict=True)]
    return len(pivots)


def check(size, targets, exact, left, right):
    # Collapse all high shifts by evaluation at z=1.
    residue = [FIELD.zero() for _ in range(size)]
    for t, w in targets.items():
        residue[t % size] += w
    rank = field_rank([[residue[(a+b) % size] for b in range(0, size, 4)]
                       for a in range(size)])
    assert rank == size//4
    # Keep carries for the actual high coefficient and nearby ones.
    sections = [set() for _ in range(size)]
    for b in right:
        sections[b % size].add(b//size)
    for shift in range(-2, 3):
        value = reference = FIELD.zero()
        for t, w in targets.items():
            target = t+size*shift
            bit = 0
            for a in left:
                if a > target:
                    break
                b = (target-a) % size
                carry = (a % size+b)//size
                high = target//size-a//size-carry
                bit ^= high in sections[b]
            assert bit == int(exact[target])
            if bit:
                value += w
            if exact[target]:
                reference += w
        assert value == reference

    # Exhibit the finite minor before taking the antidiagonal.
    top = max(targets)
    offsets = sorted(top-t for t in targets)
    assert min(targets) > 32*size**2
    assert all(y-x > 32*size**2 for x, y in zip(offsets, offsets[1:]))
    first = {}
    for g in offsets:
        first.setdefault(g % 4, g)
    xrows = by_block(left, size)
    residues = set()
    for n in range(size, 2*size):
        a = n+6*n*n
        assert xrows[a//size] == [a]
        residues.add(a % size)
    assert len(residues) == size
    r = top % size
    selected = []
    for g in first.values():
        for n in range(size//4, size//2):
            b = 4*n+8*n*n
            selected.append((g+b-r+size-1)//size)
    rows = {j: [FIELD.zero() for _ in range(size)] for j in selected}
    for g in offsets:
        for b in right:
            j = (g+b-r+size-1)//size
            if j in rows:
                rows[j][r+j*size-g-b] += targets[top-g]
    finite = field_rank(list(rows.values()))
    assert finite == len(first)*size//4
    return rank, finite


def by_block(values, size):
    result = {}
    for value in values:
        result.setdefault(value//size, []).append(value)
    return result


def controls():
    q, k, length = 503, 87, 6
    assert k == (2**20+24*q-1)//(24*q)
    limit = 1 << 20
    exact = euler(1, limit, 2)
    for stride in (4, 8):
        exact = exact.mul_low(euler(stride, limit, 2), limit)
    left, right = unary(limit-1)
    for size in (4, 8, 16, 32):
        products(size)
    addresses = set()
    for b, a1 in ((175, 156), (176, 156), (176, 87), (192, 87), (194, 87)):
        assert 2*k <= b < 3*k and k <= a1 < 2*k
        targets = {}
        for j, a in enumerate((k, a1)):
            for i in range(length):
                t = (q-1)//2+q*(a+b*i)
                assert 0 < t < limit-64 and 24*t+13 < q**3
                targets[t] = targets.get(t, FIELD.zero())+U**(i+j*length)
        assert all(not w.is_zero() for w in targets.values())
        ranks = [check(size, targets, exact, left, right) for size in (4, 8, 16, 32)]
        print("Stride, second start, univariate lower and finite ranks", b, a1, ranks)
        addresses.update(t+shift*size for t in targets for shift in range(-2, 3)
                         for size in (4, 8, 16, 32))
    primes = marks = 0
    for t in addresses:
        label = 24*t+13
        # A nonsquare has exactly one divisor below its root per divisor pair.
        pairs = sum(label % d == 0 for d in range(1, isqrt(label)+1, 2))
        assert pairs % 2 == int(exact[t])
        assert (pairs == 1) == bool(fmpz(label).is_prime())
        primes += pairs == 1
        marks += pairs % 2
    print("Distinct labels, primes, marks", len(addresses), primes, marks)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 192
    ctx.threads = 1
    started = process_time()
    bounds()
    controls()
    print("CPU seconds", round(process_time()-started, 3))
