"""Shared 2-adic conic interpolation at the Mersenne indices of the seventh eta power."""

from dataclasses import dataclass
from math import comb, gcd, isqrt
from time import process_time

from flint import fmpz, fmpz_mat, fmpz_poly


@dataclass(frozen=True)
class Window:
    first: int
    last: int
    degree: int
    layers: int

    @property
    def dimension(self):
        return (2*self.degree + 1)*(self.layers + 1)

    @property
    def fixed(self):
        return self.first == self.last

    def index_bits(self, s):
        """Upper bound on log2(index) before coordinate weights."""
        d = self.degree
        total = s*d*self.dimension
        tail = 2*d*s - (self.first-2)
        while tail > 0 and not self.fixed:
            terms = (tail+s-1)//s
            total += terms*tail - terms*(terms-1)//2*s
            tail -= self.first-2
        return total

    def sufficient(self, s):
        d, k, size = self.degree, self.layers, self.dimension
        cost = self.index_bits(s) + d*(d+1)*(k+1)*((self.last-1)//2)
        cost += (self.last-self.first)*k*size//2
        # Round log2(size) upwards in the LLL and evaluation bound.
        overhead = size - 1 + 2*(size-1).bit_length()
        return 4*size*(2*d*s) > 4*cost + size*overhead

    def cell_bits(self):
        # The margin is concave in s over the tested interval.
        low, high = self.last//4, (self.last+1)//2
        if not self.sufficient(high):
            raise ValueError("narrower window required")
        while high-low > 1:
            mid = (low+high)//2
            if self.sufficient(mid):
                high = mid
            else:
                low = mid
        return high


def root_one(value, bits):
    """The 2-adic square root congruent to 1 mod 4, given a unit 1 mod 8."""
    assert value % 8 == 1
    root, precision = 1, 3
    while precision <= bits:
        precision = min(2*precision-2, bits+1)
        modulus = 1 << (precision-1)
        root = (root + ((value-root*root)//2)*pow(root, -1, modulus)) % modulus
    assert root % 4 == 1 and (root*root-value) % (1 << (bits+1)) == 0
    return root


def series(window, s, a0):
    """Coefficients of b(u,z) at a=a0+u on the branch b=1 mod 4."""
    width = 2*window.degree
    bits = width*s
    depth = 0 if window.fixed else (bits-1)//(window.first-2)
    extra = width + depth + 3
    modulus = 1 << (bits+extra)
    rhs = {(0, 0): -1-4*a0*a0, (1, 0): -8*a0, (2, 0): -4}
    if window.fixed:
        rhs[0, 0] += 1 << window.first
    else:
        rhs[0, 1] = 1 << window.first
    inv_three = pow(3, -1, modulus)
    b0 = root_one(rhs[0, 0]*inv_three % modulus, bits+extra-1)
    inverse = pow(b0, -1, modulus)
    b = {(0, 0): b0}
    for j in range(depth+1):
        for i in range(width):
            if (i, j) == (0, 0):
                continue
            total = rhs.get((i, j), 0)*inv_three
            for v in range(j+1):
                for u in range(i+1):
                    if (u, v) not in ((0, 0), (i, j)):
                        total -= b[u, v]*b[i-u, j-v]
            assert total % 2 == 0
            b[i, j] = (total//2)*inverse % modulus
            assert b[i, j] % (1 << (j*(window.first-2))) == 0
    return b, depth


def interpolate(window, s, a0):
    """Return P(a,z)+bQ(a,z) vanishing on the entire cell and exponent window."""
    b, depth = series(window, s, a0)
    d, k = window.degree, window.layers
    bits = 2*d*s
    powers = [(j, h, i) for i in range(k+1) for h in (0, 1) for j in range(d+1-h)]
    shifts = [(window.last-1)//2*(j+h) + (window.last-window.first)*i
              for j, h, i in powers]
    constraints = [(r, t) for t in range(k+depth+1) for r in range(2*d)
                   if bits > r*s + max(0, t-k)*(window.first-2)]
    size = len(powers)
    relations = []
    for col, (j, h, i) in enumerate(powers):
        row = []
        for r, t in constraints:
            value = 0
            for v in range(min(j, r)+1):
                factor = b.get((r-v, t-i), 0) if h else int(r == v and t == i)
                value += comb(j, v)*a0**(j-v)*factor
            row.append(value % (1 << (bits-r*s)))
        relations.append(row + [int(other == col) for other in range(size)])
    nc = len(constraints)
    for index, (r, _) in enumerate(constraints):
        row = [0]*(nc+size)
        row[index] = 1 << (bits-r*s)
        relations.append(row)
    echelon = fmpz_mat(relations).hnf()
    lattice = fmpz_mat([[echelon[nc+i, nc+j] << shifts[j] for j in range(size)]
                        for i in range(size)])
    # The modular block has a d-1 bit defect per layer at most.
    index_bits = sum(int(echelon[nc+i, nc+i]).bit_length()-1 for i in range(size))
    lower = (k+1)*(d*s*(2*d+1) - (d-1))
    assert lower <= index_bits <= window.index_bits(s)
    reduced = lattice.lll(gram="exact")
    norm = sum(abs(reduced[0, j]) for j in range(size))
    assert 0 < norm < (1 << bits)
    coefficients = [int(reduced[0, j]) >> shifts[j] for j in range(size)]
    for index, (r, _) in enumerate(constraints):
        assert sum(c*row[index] for c, row in zip(coefficients, relations[:size], strict=True)
                   ) % (1 << (bits-r*s)) == 0
    return dict(zip(powers, coefficients, strict=True))


def points(auxiliary, p, first, s, a0):
    """Use an ordinary integer polynomial at this exponent, resolving rare zero slices."""
    terms = [fmpz_poly([]), fmpz_poly([])]
    for (j, h, i), c in auxiliary.items():
        terms[h][j] += c << ((p-first)*i)
    left, right = terms
    n = (1 << p)-1
    equation = 3*left**2 + fmpz_poly([-n, 0, 4])*right**2
    if not equation:
        return None
    results = set()
    for root, _ in equation.roots():
        a = int(root)
        if a % (1 << s) != a0 or a % 3 != 1 or 4*a*a >= n:
            continue
        b = isqrt((n-4*a*a)//3)
        b = b if b % 4 == 1 else -b
        if 4*a*a + 3*b*b == n:
            assert b % 4 == 1 and left(a) + b*right(a) == 0
            results.add((a, b))
    return results


def cell(window, s, a0):
    auxiliary = interpolate(window, s, a0)
    result = {}
    exceptions = 0
    for p in range(window.first, window.last+1, 2):
        solutions = points(auxiliary, p, window.first, s, a0)
        if solutions is None:
            exceptions += 1
            single = Window(p, p, window.degree, 0)
            specialized = interpolate(single, s, a0)
            solutions = points(specialized, p, p, s, a0)
            assert solutions is not None
        result[p] = solutions
    assert exceptions <= window.layers
    return result, exceptions


def direct(n):
    result = set()
    for a in range(1, isqrt(n//4)+1, 2):
        b = isqrt((n-4*a*a)//3)
        if 4*a*a+3*b*b == n:
            result.add((a if a % 3 == 1 else -a, b if b % 4 == 1 else -b))
    return result


def coefficients(limit):
    """Ordinary truncated eta products built from their individual factors."""
    def product(powers):
        coeff = [1] + [0]*limit
        for base, multiplicity in powers.items():
            for step in range(base, limit+1, base):
                for _ in range(abs(multiplicity)):
                    if multiplicity < 0:
                        for i in range(step, limit+1):
                            coeff[i] += coeff[i-step]
                    else:
                        for i in range(limit, step-1, -1):
                            coeff[i] -= coeff[i-step]
        return coeff
    count = product({2: 2, 8: 1, 12: 2, 1: -1, 4: -1, 24: -1})
    signed = product({2: 2, 4: 5, 1: -1, 8: -2})
    parity = product({1: 7})
    for j in range(limit+1):
        n = 24*j+7
        reps = direct(n)
        assert count[j] == len(reps) and signed[j] == sum(a for a, _ in reps)
        assert count[j] % 2 == signed[j] % 2 == parity[j] % 2
        assert (count[j] == 1 and gcd(n, signed[j]) == 1) == bool(fmpz(n).is_prime())
    print("Euler product and primality comparisons", limit+1)


def exhaustive(window):
    s = window.cell_bits()
    combined = {p: set() for p in range(window.first, window.last+1, 2)}
    start = process_time()
    for a0 in range(1, 1 << s, 2):
        results, _ = cell(window, s, a0)
        for p in combined:
            combined[p].update(results[p])
    end = process_time()
    for p, reps in combined.items():
        n = (1 << p)-1
        assert reps == direct(n)
        assert (len(reps) == 1 and gcd(n, sum(a for a, _ in reps)) == 1) == bool(fmpz(n).is_prime())
    print("all cells", 1 << (s-1), "counts", {p: len(r) for p, r in combined.items()},
          "CPU lattice / direct", round(end-start, 4), round(process_time()-end, 4))


def check_jet_determinants():
    """Verify the determinant valuation using actual conic Taylor coefficients."""
    tests = 0
    for d in range(1, 21):
        for p in (83, 127):
            for a0 in (1, 5, 13, 31):
                # One extra column of coefficients includes b[2d].
                b, _ = series(Window(p, p, d+1, 0), 3, a0)
                block = fmpz_mat([[b[i+j+2, 0] for j in range(d)] for i in range(d)])
                assert int(block.det()) % (2 << d) == 1 << d
                tests += 1
    print("exact Taylor determinants", tests)


def known_point(p):
    """Cornacchia witness for a known Mersenne prime, outside the extraction method."""
    n = (1 << p)-1
    x, y = n, pow(n-3, 1 << (p-2), n)
    while y*y > n:
        x, y = y, x % y
    a, b = y//2, isqrt((n-y*y)//3)
    assert 4*a*a + 3*b*b == n
    return a if a % 3 == 1 else -a, b if b % 4 == 1 else -b


def planted(window, p):
    point = known_point(p)
    s = window.cell_bits()
    start = process_time()
    result, exceptions = cell(window, s, point[0] % (1 << s))
    assert result[p] == {point}
    print("witness", p, "width", s, "dimension", window.dimension,
          "fallbacks", exceptions, "CPU", round(process_time()-start, 4))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the arithmetic checks")
    coefficients(512)
    check_jet_determinants()
    for interval in [(17, 19), (21, 25), (23, 29), (27, 33)]:
        exhaustive(Window(*interval, 1, 0))
    planted(Window(509, 525, 2, 1), 521)
    planted(Window(1269, 1283, 2, 2), 1279)
    for d, k in [(1, 0), (2, 2), (8, 23), (25, 100)]:
        real = Window(332_192_807, 332_268_407, d, k)
        bits = real.cell_bits()
        assert real.sufficient(bits) and not real.sufficient(bits-1)
        print("target", d, k, "dimension", real.dimension, "width", bits)
