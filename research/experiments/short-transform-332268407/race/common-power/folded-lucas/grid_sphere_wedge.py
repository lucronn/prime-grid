"""Check signed-strip coincidences with small bases for a high power of two."""
from hashlib import sha256
from math import isqrt
from time import process_time

from flint import arb, ctx, fmpz_mat
import numpy as np

from grid_record_normscan import LENGTH, MASK, MASK_SHA, RESIDUES
from grid_record_phasepair import admissible
from grid_translate_family import B, J, R

LOW_BITS = 320
MOD = 1 << LOW_BITS
PRECISION = 1536
DEPTH = 2*R - 18
LIMIT = 1 << 14
PHASE_CASES = ((6, 0), (4, 1), (3, 2), (1, 3), (0, 4))


def bezout(x, y):
    a, b, c, d = 1, 0, 0, 1
    while y:
        q, r = divmod(x, y)
        x, y = y, r
        a, c = c, a-q*c
        b, d = d, b-q*d
    if x < 0:
        return -x, -a, -b
    return x, a, b


def integer(value):
    result = value.unique_fmpz()
    if result is None:
        raise ArithmeticError("Increase interval precision")
    return int(result)


# Each column holds the low residues, then scaled real coordinates in (1, theta).
def combine(a, u, b, v):
    return ((a*u[0]+b*v[0]) % MOD, (a*u[1]+b*v[1]) % MOD,
            a*u[2]+b*v[2], a*u[3]+b*v[3])


def product(u, v, g):
    """theta^2 = theta + g. The two scale exponents add."""
    a, b, x, y = u
    c, d, w, z = v
    return ((a*c+g*b*d) % MOD, (a*d+b*c+b*d) % MOD,
            x*w+g*y*z, x*z+y*w+y*z)


def determinant(u, v):
    return u[2]*v[3]-u[3]*v[2]


def length(u):
    return u[2]*u[2]+u[3]*u[3]


def reduce_basis(u, v):
    """Floats select column operations only. Enclosures certify the result."""
    for _ in range(256):
        if float(length(v)) < float(length(u)):
            u, v = v, u
        ratio = (u[2]*v[2]+u[3]*v[3])/length(u)
        q = round(float(ratio))
        if not q:
            assert integer(determinant(u, v)) in (-1, 1)
            return u, v
        v = combine(1, v, -q, u)
    raise ArithmeticError("Basis reduction failed")


def square_basis(u, v, g):
    """The product columns span a lattice of normalized area one."""
    p, q, s = product(u, u, g), product(u, v, g), product(v, v, g)
    a = integer(determinant(p, q))
    b = integer(determinant(p, s))
    c = integer(determinant(q, s))
    common, i, j = bezout(a, b)
    divisor, l, m = bezout(common, c)
    assert divisor == 1 and common % 2
    second = combine(i, q, j, s)
    auxiliary = combine(b//common, q, -a//common, s)
    first = combine(l, p, m, auxiliary)
    return reduce_basis(first, second)


def extend_basis(u, v, g, scale):
    """Impose one more zero bit at the even root of theta^2-theta-g."""
    if (u[0]+u[1]) % 2 == 0:
        u, v = v, u
    assert (u[0]+u[1]) % 2
    if (v[0]+v[1]) % 2:
        v = combine(1, v, -1, u)
    norm = integer(u[2]*u[2] + u[2]*u[3] - g*u[3]*u[3])
    if norm % 2:
        u = combine(1, u, 1, v)
    u = (u[0], u[1], u[2]*scale, u[3]*scale)
    v = (2*v[0] % MOD, 2*v[1] % MOD, v[2]*(2*scale), v[3]*(2*scale))
    return reduce_basis(u, v)


def basis(discriminant, depth):
    assert discriminant % 8 == 1 and depth >= 1
    g = (discriminant-1)//4
    u = (1, 0, arb(1), arb(0))
    v = (0, 1, arb(0), arb(1))
    scale = arb(2).sqrt()/2
    for bit in bin(depth)[2:]:
        u, v = square_basis(u, v, g)
        if bit == "1":
            u, v = extend_basis(u, v, g, scale)
    return u, v


def separation(u, v):
    """Certify a lower bound on the squared length of every nonzero relation."""
    lattice = fmpz_mat([[1, 0, u[1]], [0, 1, v[1]], [0, 0, MOD]])
    reduced, change = lattice.lll(transform=True)
    assert abs(change.det()) == 1 and reduced == change*lattice
    gram = reduced*reduced.transpose()
    a = int(gram[0, 0])
    b = int(gram[0, 0]*gram[1, 1]-gram[0, 1]**2)
    assert a > 0 and b > 0 and gram.det() == MOD**2
    return min(a, b//a, MOD**2//b)


def kernels(limit):
    """All squarefree signed parts of admissible exceptional d within the bound."""
    for d in range(1-limit, limit):
        if admissible(d) and d % 8 == 1 and all(d % (k*k) for k in range(3, isqrt(abs(d))+1, 2)):
            yield d


def direct_basis_checks():
    """Compare with the exact even root lifted one bit at a time."""
    depths = (1, 2, 3, 5, 8, 13, 32, 63, 128, 319, 320, 321, 512, 601)
    tests = 0
    for d in (*kernels(128), -16375, 16377):
        root = 0
        g = (d-1)//4
        for depth in range(1, depths[-1]+1):
            root += (root*root-root-g) & (1 << (depth-1))
            if depth not in depths:
                continue
            modulus = 1 << depth
            assert root % 2 == 0 and (root*root-root-g) % modulus == 0
            size = arb(modulus).sqrt()
            columns = []
            for a, b, x, y in basis(d, depth):
                left, right = integer(x*size), integer(y*size)
                assert (left % MOD, right % MOD) == (a, b)
                assert (left+right*root) % modulus == 0
                columns.append((left, right))
            (a, b), (c, e) = columns
            assert abs(a*e-b*c) == modulus
            tests += 1
    print("Exact root, low bits and lattice-index checks", tests)


def bounds():
    """Check the two families of bounds in units of K or K squared."""
    assert (R, B, J) == (166_096_393, 27, 189_812_531)
    assert R % 2 and (R+B) % 2 == 0 and R > LOW_BITS
    assert J == isqrt(2 << (2*B)) and 2*J < 536_838_145
    # cosh(2(h+1) log(1+sqrt(2))) is the rational part of (3+2sqrt(2))^(h+1).
    p, q = 1, 0
    for expected_shift, (loss, shift) in enumerate(PHASE_CASES):
        assert shift == expected_shift
        p, q = 3*p+4*q, 2*p+3*q
        scale = 1 << loss
        assert loss <= B-1 and p*p-2*q*q == 1
        assert max(4, 2*(p-1))*scale**2 <= LIMIT
        assert 2*q*scale < 2**20
        print("Loss, maximum shift, d lower and upper (strict), |m|/K upper",
              loss, shift, -2*(p-1)*scale**2, 4*scale**2, 2*q*scale)
    # For a transformed strip label, d=1-b and 2-d=1+b.
    assert 2*LIMIT + LIMIT*(2+LIMIT) < (1 << 20)**2
    assert isqrt(LIMIT-1) < 128 and (1 << (2*7)) == LIMIT
    assert DEPTH <= 2*R-2*6-2 and R-DEPTH//2 == 9
    assert 2*R-6-1 > R+B+21
    assert 21+B+9+12 == 69 and 2**138+128**2 < 2**160


def strip_checks():
    """Enumerate a small strip directly, including both signs of each isometry row."""
    r, b = 11, 4
    stride, width, height = 1 << r, 1 << b, 1 << (r+b)
    radius = isqrt(2*width**2)
    labels = {1+stride*j: j for j in range(-radius, radius+1)
              if j % 2 and (1+stride*j) % 3}
    rows = [(a, t, c) for c in range(-24, 25) for a in range(-34, 35)
            for t in range(-34, 35) if a*a+t*t-2*c*c == 1]
    hits = 0
    direct = set()
    for z, i in labels.items():
        n = 2*height**2-z*z
        for y in range(1, isqrt(n//2)+1, 2):
            x = isqrt(n+2*y*y)
            if x*x != n+2*y*y or x <= 2*y:
                continue
            if abs(z) > 2*y:
                for candidate in (x, -x):
                    if candidate in labels:
                        direct.add(tuple(sorted((i, labels[candidate]))))
            for a, t, c in rows:
                transformed = a*x+t*z+2*c*y
                if transformed not in labels:
                    continue
                j = labels[transformed]
                middle = 1+stride*((i+j)//2)
                offset = (i-j)//2
                d = 1-t
                m = c*x+a*y
                assert m*m == d*middle**2+(2-d)*stride**2*(offset**2-d*width**2)
                if t == 0:
                    assert abs(offset) == width
                hits += 1
    expected = {(i-2*width, i) for i in labels.values()
                if 2*width < 3*i < 4*width and i-2*width in labels.values()}
    assert direct == expected and direct
    print("Reduced strip labels, isometry rows, hits, swaps", len(labels), len(rows), hits, len(direct))


def swaps():
    """Only the two known points can swap their positive square coordinates."""
    packed = np.fromfile(MASK, dtype=np.uint8)
    assert sha256(packed).hexdigest() == MASK_SHA
    packed = packed.reshape(len(RESIDUES), -1)
    width = 1 << B
    expected = {3: (7_456_540, 771_015, 770_291, 64_097),
                9: (7_456_541, 770_481, 770_904, 64_340)}
    total = 0
    for residue, reference in expected.items():
        partner = (residue-2*width) % 12
        left = -J+(J+residue) % 12
        right = -J+(J+partner) % 12
        offset = (2*width-left+right)//12
        low = (2*width//3+1-left+11)//12
        high = (4*width//3-left)//12
        assert left-right+12*offset == 2*width and offset <= low <= high < LENGTH
        assert 3*(left+12*(low-1)) < 2*width < 3*(left+12*low)
        assert 3*(left+12*high) < 4*width < 3*(left+12*(high+1))
        a = np.unpackbits(packed[RESIDUES.index(residue)], bitorder="little")[low:high+1]
        b = np.unpackbits(packed[RESIDUES.index(partner)], bitorder="little")[low-offset:high+1-offset]
        result = len(a), int(a.sum()), int(b.sum()), int((a & b).sum())
        assert result == reference
        total += result[-1]
        print("Signed classes, legal, first, second, both", residue, partner, *result)
    assert total == 128_437
    print("Pairs among screened labels", total)


def target(limit):
    assert limit <= LIMIT
    shortest, largest, count = 1 << LOW_BITS, 0, 0
    begin = process_time()
    for d in kernels(limit):
        u, v = basis(d, DEPTH)
        size = float(length(u)+length(v))
        assert length(u)+length(v) < 2**24
        minimum = separation(u, v)
        assert minimum > 2**160
        count += 1
        if minimum < shortest:
            shortest, closest = minimum, d
        largest = max(largest, size)
        if d in (-7, -15, -23, -31, 17):
            print("Kernel, normalized length sum, squared bound bits", d, size, minimum.bit_length())
    if limit == LIMIT:
        assert count == 3318
    print("Limit, kernels, max normalized sum, weakest kernel, squared length bound, CPU seconds",
          limit, count, largest, closest, shortest, process_time()-begin)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = PRECISION
    bounds()
    direct_basis_checks()
    strip_checks()
    swaps()
    target(LIMIT)
