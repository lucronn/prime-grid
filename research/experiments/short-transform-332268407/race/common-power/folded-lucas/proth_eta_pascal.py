"""Check Pascal truncation and interval-pair rank for modular inversion."""

from fractions import Fraction
from math import prod
from time import process_time

from proth_eta_erasure import COUNT, EXPONENT, trial_support, verified_tile
from proth_eta_histogram import MODULI


def order(poly, size):
    return (poly & -poly).bit_length()-1 if poly else size


def multiply(left, right, size):
    result = 0
    while left:
        term = left & -left
        result ^= right << (term.bit_length()-1)
        left ^= term
    return result & ((1 << size)-1)


def rank(rows):
    pivots = {}
    for row in rows:
        while row:
            bit = row.bit_length()-1
            if bit not in pivots:
                pivots[bit] = row
                break
            row ^= pivots[bit]
    return len(pivots)


def window_family(size, length, step, images, inverses):
    """Use separate bit sets for Pascal coefficients, indices and inverse indices."""
    polys, direct, inverse = [], [], []
    for start in range(size):
        poly = members = partners = 0
        for j in range(length):
            x = (start+step*j) % size
            poly ^= images[x]
            members |= 1 << x
            partners |= 1 << inverses[x]
        assert order(poly, size) == length-1
        polys.append(poly)
        direct.append(members)
        inverse.append(partners)

    for start, poly in enumerate(polys):
        for other in range(start+1, size):
            shift = other-start
            predicted = min(size, length-1+(shift & -shift))
            assert order(poly ^ polys[other], size) == predicted
    assert rank(polys) == size-length+1
    count = max(0, size-step*(length-1))
    assert rank(polys[:count]) == count
    return polys[:count], direct[:count], inverse[:count]


def check_tables():
    windows = tables = products = 0
    for m in range(4, 9):
        w = 1 << m
        size = w//4
        pascal = [1]
        for _ in range(1, size):
            pascal.append(pascal[-1] ^ (pascal[-1] << 1))
        for c, sign in ((1, 1), (3, -1)):
            logs = {sign*pow(5, j, w) % w: j for j in range(size)}
            images = [pascal[logs[c+4*x]] for x in range(size)]
            inverses = [(pow(c+4*x, -1, w)-c)//4 for x in range(size)]
            # Map X^k = (1+g)^k by linearity in the g basis.
            for k, expansion in enumerate(pascal):
                transformed = 0
                for x in range(k+1):
                    if (expansion >> x) & 1:
                        transformed ^= images[x]
                assert order(transformed, size) == k

            families = {}
            for i in range(m-1):
                for step in (1, 3, 5):
                    length = 1 << i
                    family = window_family(size, length, step, images, inverses)
                    windows += size
                    if family[0]:
                        families[length, step] = family

            for (n, r), (left, members, _) in families.items():
                for (h, s), (right, _, partners) in families.items():
                    rows = []
                    for i, bits in enumerate(members):
                        row = 0
                        for j, inverse in enumerate(partners):
                            parity = (bits & inverse).bit_count() & 1
                            row |= parity << j
                            if i == 0 or j == len(partners)-1:
                                poly = multiply(left[i], right[j], size)
                                assert poly.bit_count() % 2 == parity
                                products += 1
                        rows.append(row)
                    lower = max(0, size-r*(n-1)-s*(h-1))
                    upper = max(0, size-n-h+2)
                    assert lower <= rank(rows) <= upper
                    tables += 1
    print("Cyclic windows", windows, "nonwrapping tables", tables, "products", products)


def check_archived_pair():
    """Use small rational bounds and exponents only, including for the two endpoints."""
    a, t = 1_073_743_397, 40_543_234
    records = verified_tile(trial_support())
    assert (a, t) in records
    m = EXPONENT
    h = 2+3*t
    assert m == 332_192_807 and COUNT == 1 << 26
    assert 3*COUNT < a < 1 << 31 and m-4 > 166_096_418
    assert (1+h*pow(2, m, a)) % a == 0
    b_mod_12 = (1+h*pow(2, m, 12))*pow(a, -1, 12) % 12
    assert (a % 12, b_mod_12) == (5, 1)
    step = 12*prod(MODULI)
    assert step % 8 == 4 and step % 27 == 0
    assert all(step % q == 0 for q in MODULI)
    log_length = m-93
    margin = Fraction(6, 1 << 40)
    assert Fraction(2*step, 1 << (m-log_length)) < margin
    low = Fraction(h, a)-margin
    high = Fraction(h, a)+Fraction(1, 1 << 128)
    assert Fraction(1, 16) < low < high < Fraction(1, 8)
    assert a*high < 3*COUNT
    assert (low*2**31)//1 == (high*2**31)//1 == 243_259_051
    assert log_length+1 == 332_192_715 < m-2
    print("Verified records", len(records), "known factor", a, "label", t)
    print("Common step", step, "first different degree 2^", log_length+1, "- 1")


if __name__ == "__main__":
    start = process_time()
    check_tables()
    check_archived_pair()
    print("CPU seconds", round(process_time()-start, 3))
