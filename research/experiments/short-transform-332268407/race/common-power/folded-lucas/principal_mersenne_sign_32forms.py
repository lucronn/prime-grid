"""Mersenne q=32p+1 sign from integral forms of rank at most eight."""

from collections import Counter
from functools import lru_cache
from itertools import product
from math import gcd, isqrt
from time import process_time

from flint import fmpz, fmpz_mat

from principal_window import prime_table


def root16(q):
    z = fmpz(q-1)
    for _ in range(3):
        z = z.sqrtmod(q)
    assert pow(int(z), 8, q) == q-1
    return int(z)


def shortest(q, roots):
    """Return a certified vector of norm squared q in the vanishing lattice."""
    poly = [1]
    for z in roots:
        prod = [0]+poly
        for i, coeff in enumerate(poly):
            prod[i] = (prod[i]-z*coeff) % q
        poly = prod
    r = len(roots)
    basis = [[0]*i+[q]+[0]*(2*r-i-1) for i in range(r)]
    basis += [[0]*i+poly+[0]*(r-i-1) for i in range(r)]
    reduced = fmpz_mat(basis).lll(delta=0.999)
    for row in reduced.tolist():
        v = tuple(map(int, row))
        if sum(c*c for c in v) == q:
            return v
    return enumerate_vector(q, reduced)


def enumerate_vector(q, basis):
    """Finite fallback from the squared norms of the dual basis vectors."""
    inverse = (basis*basis.transpose()).inv()
    limits = [isqrt(int(q*inverse[i, i])) for i in range(basis.nrows())]
    for coeffs in product(*(range(-r, r+1) for r in limits)):
        row = (fmpz_mat([list(coeffs)])*basis).tolist()[0]
        vector = tuple(map(int, row))
        if sum(c*c for c in vector) == q:
            return vector
    raise ArithmeticError("No certified Jacobi vector in the lattice")


@lru_cache(maxsize=None)
def canonical(n, mask):
    return min((tuple(sorted(j*u % n for j in mask)), u) for u in range(1, n, 2))


def conjugate(v, u):
    h = len(v)
    result = [0]*h
    for j, value in enumerate(v):
        power = j*u % (2*h)
        result[power % h] = value if power < h else -value
    return tuple(result)


def rotate(v):
    return (-v[-1],)+v[:-1]


def recover(coarse, vector):
    """Fix a cyclic shift by parity, then its sign by the first moment."""
    h = len(coarse)
    for _ in range(h):
        if all((a-b) % 2 == 0 for a, b in zip(coarse, vector)):
            break
        vector = rotate(vector)
    else:
        raise ArithmeticError("No matching phase")
    small = tuple((a+b)//2 for a, b in zip(coarse, vector))
    large = tuple((a-b)//2 for a, b in zip(coarse, vector))
    assert min(small+large) >= 0
    moment = sum(i*c for i, c in enumerate(coarse))+h*sum(large)
    assert moment % h == 0
    return small+large if moment % (2*h) == 0 else large+small


def masked(p):
    """Use two-dimensional through eight-dimensional norm forms on a prime pair."""
    q = 32*p+1
    assert p % 2 and fmpz(p).is_prime() and fmpz(q).is_prime()
    root = root16(q)
    roots = [pow(root, j, q) for j in range(16)]

    @lru_cache(maxsize=None)
    def lattice(order, mask):
        return shortest(q, [roots[j*(16//order)] for j in mask])

    @lru_cache(maxsize=None)
    def vector_for(n, mask):
        h = n//2
        if all((j+h) % n in mask for j in mask):
            smaller = vector_for(h, tuple(j for j in mask if j < h))
            return tuple(value for term in smaller for value in (term, 0))
        target, step = canonical(n, mask)
        return conjugate(lattice(n, target), step)

    @lru_cache(maxsize=None)
    def counts(n, a, b):
        if n == 1:
            return (q-2,)
        h = n//2
        coarse = counts(h, a % h, b % h)
        if a == b == 0:
            return (q-2,)+(0,)*(n-1)
        if not a or not b or (a+b) % n == 0:
            vector = (-1,)+(0,)*(h-1)
        else:
            mask = tuple(j for j in range(1, n, 2) if (a*j) % n+(b*j) % n < n)
            assert len(mask)*2 == h
            vector = vector_for(n, mask)
        return recover(coarse, vector)

    rows = []
    for b in range(16):
        row = [0]*8
        for a in range(16):
            c = counts(16, a, b)
            for j in range(8):
                row[j] += c[j]-c[j+8]
        rows.append(row)
    bins = []
    for j in range(16):
        value = 0
        for b, row in enumerate(rows):
            phase = (j*b) % 16
            value += row[phase % 8]*(1 if phase < 8 else -1)
        assert value % 256 == 0 and value >= 0
        bins.append(value//256)
    assert sum(bins) == 2*p-1
    odd, = [j for j, c in enumerate(bins) if c % 2]
    weight = sum(j*c for j, c in enumerate(bins))-odd
    index = (16-weight-16*((p-1)//2))*pow(5, -1, 32) % 32
    assert index % 16 == odd

    def jacobi(a):
        c = counts(16, a, 8)
        return [c[j]-c[j+8] for j in range(8)]

    gaussian = jacobi(4)
    quadratic = jacobi(2)
    x, y = gaussian[0], abs(gaussian[4])
    c, z = quadratic[0], abs(quadratic[2])
    assert x*x+y*y == c*c+2*z*z == q
    assert x % 2 and c % 2
    result = root, bins, index, (x, y, c, z), lattice.cache_info().currsize
    assert lattice.cache_info().currsize == 4
    counts.cache_clear()
    vector_for.cache_clear()
    lattice.cache_clear()
    return result


def literal(p, root):
    q = 32*p+1
    log = {pow(root, j, q): j for j in range(16)}
    bins = [0]*16
    for t in range(2, q):
        if pow(t, 2*p, q) == 1:
            bins[log[pow(1-t, 2*p, q)]] += 1
    return bins


def cases():
    for p in prime_table(12_000):
        if p > 2 and fmpz(32*p+1).is_prime():
            yield p
    used = 0
    for p in range(335_544_235, 335_554_235, 2):
        if fmpz(p).is_prime() and fmpz(32*p+1).is_prime():
            yield p
            used += 1
            if used == 12:
                break
    # Two additional, known positive controls.
    yield 335_551_121
    yield 335_554_151


def colliding_coordinates():
    controls = []
    for p, expected in ((1049, 0), (19001, 16)):
        _, _, index, (x, y, c, z), _ = masked(p)
        if x % 4 == 3:
            x = -x
        if c % 4 == 3:
            c = -c
        assert index == expected
        assert pow(2, p, 32*p+1) == (1 if expected == 0 else 32*p)
        controls.append((x % 256, y % 64, c % 128, z % 32))
    assert controls[0] == controls[1]


def main():
    scales = Counter()
    forms = Counter()
    observed = Counter()
    checked = 0
    first = {}
    start = process_time()
    for p in cases():
        q = 32*p+1
        root, bins, index, (x, y, c, z), count = masked(p)
        scales[count] += 1
        if p < 2000:
            assert bins == literal(p, root)
            checked += 1
        direct = pow(2, p, q)
        assert pow(root, index, q) == direct*direct % q
        assert (index == 0) == (direct == 1)
        assert (index == 16) == (direct == q-1)
        assert (y % 8 == 0) == (index % 4 == 0)
        assert (y % 16 == 0) == (index % 8 == 0)
        passed = y % 16 == 0 and z % 4 == 0 and (y//16-z//4) % 2 == 0
        assert passed == (index % 16 == 0)
        scale = "small" if p < 100_000_000 else "prize"
        observed[scale, gcd(index, 32)] += 1
        forms[scale] += 1
        if scale == "prize":
            first.setdefault(gcd(index, 32), (p, q, index, x, y, c, z))
    assert forms == {"small": 172, "prize": 14} and checked == 49
    assert [observed["small", k] for k in (2, 4, 8, 16, 32)] == [93, 43, 22, 8, 6]
    colliding_coordinates()
    # A sheared norm-five lattice exercises the enumeration fallback.
    assert sum(a*a for a in enumerate_vector(5, fmpz_mat([[1, 3], [3, 4]]))) == 5
    print("cases, direct bin replays, mask counts", forms, checked, scales)
    print("orders by gcd", sorted(observed.items()))
    print("first prize controls", first)
    print("CPU s", round(process_time()-start, 4))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    main()
