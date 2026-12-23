"""Shared two-window divisor exclusion and shortened Proth certificate replay."""

from fractions import Fraction
from itertools import product
from math import lcm
from time import process_time

from flint import fmpz, nmod_mat, nmod_poly

from proth_binary_interval import COUNT, LIMIT, POWER, offset
from proth_interval_nodes import interval


CUTOFF = 95_484_303
Z = nmod_poly([0, 1], 3)


def check_gap(h, m, limit, s):
    """Verify the sufficient inequalities without testing any individual label."""
    d = 2*s - m
    bits = h.bit_length()
    width = (limit//3).bit_length()
    g = bits + m - 3*s
    assert 3 <= d < s < m and limit < 3 << width
    assert h % 2 == 1
    windows = [int((h >> (k-3)) % 8) for k in (d, s)]
    assert windows == [4, 4]
    # Control the initial bound on t and the two terms in the second window.
    assert d + width + 2 <= bits-1 and s >= 3
    assert bits-s+1 <= min(bits, s)-6
    assert d + width + 2*g <= s-8
    assert Fraction(1, 3)*Fraction(65, 64)**2 + Fraction(1, 64) < Fraction(3, 8)
    return d, g, windows


def full_interval():
    h, y = interval()
    assert COUNT == 8_388_608 and LIMIT == offset(COUNT-1)
    assert h.bit_length() == 145_228_641 and y % 3 == 2
    d, g, windows = check_gap(h, POWER, LIMIT, CUTOFF)
    assert (d, g) == (4_004_405, 45_739_933)
    prefix = h.bit_length()-1 + POWER-CUTOFF
    complete = y.bit_length()-2
    assert prefix + CUTOFF-1 == complete == 332_192_840
    print("Window positions, top three bits", d, CUTOFF, windows)
    print("Minimum two-part exponent gap", POWER-CUTOFF+1)
    print("Prefix, scalar suffix, trace suffix, total scalar squarings",
          prefix, CUTOFF-1, CUTOFF-2, complete)


def accepts_trace(v, n, s):
    for _ in range(s-2):
        v = (v*v-2) % n
    return v == 0


def scaled_intervals():
    """Construct smaller L explicitly. Test supplied checkpoints in both forms."""
    labels = hits = 0
    for count, m, s in [(2, 21, 15), (3, 41, 24), (4, 51, 33),
                        (4, 61, 38), (6, 75, 55), (7, 157, 82)]:
        limit = offset(count-1)
        h = lcm(*(k for k in range(1, limit+1, 2) if k % 3))**2
        check_gap(h, m, limit, s)
        y = h << m
        assert y % 3 == 2
        found = []
        for j in range(count):
            assert h % offset(j) == 0
            n = 1+y//offset(j)
            actual = bool(fmpz(n).is_prime())
            x = pow(3, y >> s, n)
            v = (x+pow(x, -1, n)) % n
            assert actual == (pow(x, 1 << (s-1), n) == n-1)
            assert actual == accepts_trace(v, n, s)
            assert actual == (pow(3, (n-1)//2, n) == n-1)
            if actual:
                found.append(j)
        print("Scaled interval count, m, s, prime labels", count, m, s, found)
        labels += count
        hits += len(found)
    print("Scaled labels, primes", labels, hits)


def det_series(negative):
    """Reverse det(XI+P) to obtain det(I+zP) from the matrix -P."""
    return nmod_poly(list(reversed(negative.charpoly().coeffs())), 3)


def determinant(n, stride, start):
    """A single block, optionally deleting the row and column at residue 1."""
    size = n-start
    negative = nmod_mat(size, size, 3)
    for x in range(start, n):
        target = stride*x % n
        if target >= start:
            negative[target-start, x-start] = 2
    return det_series(negative)


def unit_part(poly):
    """Order at z=1 and the corresponding nonzero leading coefficient."""
    assert poly
    order = 0
    while not poly(1):
        poly = poly // (Z-1)
        order += 1
    return order, int(poly(1))


def pooled_control():
    """Read one double-pole coefficient from two dense determinants."""
    ns = (17, 41, 65)
    starts = (0, 16, 56)
    size = sum(n-1 for n in ns)
    matrix = nmod_mat(2*size, 2*size, 3)
    for n, start in zip(ns, starts):
        stride = pow(3, 4, n)
        for x in range(1, n):
            y = x*stride % n
            for shift in (start, size+start):
                matrix[shift+y-1, shift+x-1] = 2
    den = det_series(matrix)
    order, leading = unit_part(den)
    # A rank-one update produces z times the desired resolvent entry.
    for row in starts:
        for column in starts:
            matrix[size+row, column] = 2
    cases = 0
    for weights in product(range(3), repeat=3):
        for start, weight in zip(starts, weights):
            matrix[start, size+start] = weight
        num = det_series(matrix) - den
        result = 0
        if num:
            power, value = unit_part(num)
            assert power >= order-2
            if power == order-2:
                result = value*pow(leading, -1, 3) % 3
        assert result == (weights[0]+weights[1]) % 3
        cases += 1
    print("Pooled matrix size, recovered weight sums", 2*size, cases)


def starts_mod_nine(n, stride, source):
    """Run all nine initial values once around the orbit through residue one."""
    valid = []
    for start in range(9):
        index, value = 1, start
        while True:
            index = index*stride % n
            value = (3*source*(index == 1) - 4*value) % 9
            if index == 1:
                break
        if value == start:
            valid.append(start)
    return valid


def direct_controls():
    """Small blocks with both signs excluded by enumerating their actual divisors."""
    blocks = witnesses = trace_witnesses = seeds = weighted = 0
    prime_indices, recovered = [], []
    residues = set()
    for n in range(17, 401, 24):
        divisors = [j for j in range(2, n) if n % j == 0]
        prime = not divisors
        m = ((n-1) & (1-n)).bit_length()-1
        for s in range(3, m+1):
            if any((j*j-1) % (1 << (s+1)) == 0 for j in divisors):
                continue
            assert all(j % (1 << s) not in (1, (1 << s)-1) for j in divisors)
            d = 1 << (s-1)
            scalar = sum(pow(x, d, n) == n-1 for x in range(n))
            trace = sum(accepts_trace(v, n, s) for v in range(n))
            assert scalar == (d if prime else 0)
            assert trace == (d//2 if prime else 0)
            seeds += n
            witnesses += scalar
            trace_witnesses += trace
            stride = pow(3, d, n)
            period = 1
            value = stride
            while value != 1:
                value = value*stride % n
                period += 1
            assert (period % 2 == 0) == prime
            den = determinant(n, stride, 1)
            num = determinant(n, stride, 2)
            assert den == num * (1-(-Z)**period)
            dn, cn = unit_part(num)
            dd, cd = unit_part(den)
            assert dd-dn == int(prime)
            coefficient = 0
            if dd > dn:
                residue = cn*pow(cd, -1, 3) % 3
                residues.add(residue)
                coefficient = residue**2 % 3
            starts = starts_mod_nine(n, stride, 1)
            assert len(starts) == (3 if prime else 1)
            assert {x*x % 3 for x in starts} == {coefficient}
            for x in starts:
                for w in range(3):
                    outputs = starts_mod_nine(n, stride, w*x)
                    assert {y % 3 for y in outputs} == {w*prime}
                    weighted += len(outputs)
            if coefficient:
                recovered.append(blocks)
            if prime:
                prime_indices.append(blocks)
            blocks += 1
    assert recovered == prime_indices and residues == {1, 2}
    print("Dense blocks, prime blocks, both nonzero residues", blocks, len(recovered), sorted(residues))
    print("All scalar and trace starts per form, accepted", seeds, witnesses, trace_witnesses)
    print("Compatible weighted outputs over Z/9", weighted)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Verification requires assertions")
    started = process_time()
    direct_controls()
    pooled_control()
    scaled_intervals()
    full_interval()
    print("CPU seconds", round(process_time()-started, 3))
