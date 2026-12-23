"""Single-prefix identity minors at the real two-input and two-degree cuts."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, prod

from flint import fmpz

from quadratic_line_radius_strip_singular_cube_grid import HIGH, EPS, FALSE, rates
from quadratic_line_radius_strip_singular_hecke import divisor_mark


def production():
    _, low = rates(24)
    for n in (1, 2**22):
        rho = n*low-n*(n-1)*(HIGH**2+EPS)-n*FALSE
        assert rho > (1+F(1, 100))*F(1, 2**23)
        print("Width, singleton lower", n, int(rho*10**15)/10**15)
    assert 27*F(".6932") < F("18.72")
    for cut, free, count, bits in ((83_048_500, 83_048_500, 3_190_000, F("26.03")),
                                   (107_335_550, 58_761_300, 2_250_000, F(26))):
        assert F("18.72")*(2_063_689+count) < 2**27
        mean = F("18.72")*(2_063_689+F(count+1, 2))
        assert mean**bits.denominator < 2**bits.numerator
        assert count*bits+100 < min(free, 166_097_000-cut)
        assert 166_097_000 >= 2*count*bits+200
        assert count < 2**22 and 2*count < 2**25
        assert 1+8*count*2**22 < 2**47
        if cut > free:
            assert free+48_574_161+47 < cut
        print("Cut, free, primes, product log cap, masked and raw exponents",
              cut, free, count, int(count*bits), count-25, count-95)
    assert 1_125_000*52+100 < 58_761_300
    print("Actual degree cut", 107_335_550+117_510_945-3)


def graph_checks():
    checked = 0
    for n in range(1, 6):
        edges = list(combinations(range(n), 2))
        for mask in range(1 << len(edges)):
            active = [(1 << i)+(1 << j) for k, (i, j) in enumerate(edges) if mask >> k & 1]
            size = max(subset.bit_count() for subset in range(1 << n)
                       if all(subset & edge != edge for edge in active))
            assert size*(n+2*len(active)) >= n*n
            checked += 1
    print("Graphs", checked)


def residue_law():
    checked = 0
    for p in (5, 7):
        for flip in (False, True):
            cells = Counter()
            for x, y in product(range(p), repeat=2):
                for i, j in product(range(p), repeat=2):
                    first = x+p*i
                    second = (x if flip else y)+p*j
                    cells[first, second] += 1
            assert all((a-b) % p == 0 for a, b in cells) == flip
            assert set(cells.values()) == {p if flip else 1}
            assert len(cells) == p**(3 if flip else 4)
            checked += len(cells)
    marks = checks = 0
    for factors in ((5,), (7,), (5, 7)):
        P = prod(factors)
        for label in range(7, 100_000, 24):
            if label % P:
                continue
            checks += 1
            if divisor_mark(label):
                assert any(label % (P*P//p) == 0 for p in factors)
                marks += 1
    assert marks
    print("Crossed residue pairs, divisible labels, marks", checked, checks, marks)


def crt(residues, moduli):
    M = prod(moduli)
    return sum(r*(M//m)*pow(M//m, -1, m) for r, m in zip(residues, moduli)) % M


def miniature(height, k, offset, n, raw, stats):
    D, side = 2**height, 2**12
    m, K = 3*D, 8*side
    X = 2**28*m
    C = X+D*(2*pow(D, -1, 3) % 3)-1
    T = 2*X+m
    R = 2**k
    moduli = (25, 49) if raw else (5, 7)
    M = prod(moduli)
    # Freeze both bands to one. Keep b_low high enough to exercise address carry.
    cut = K*D//8
    end = offset+(n-1)*R

    def values(row, column):
        u = row[0]+side+K*column[0]
        b = row[1]+side+K*column[1]
        start, stride = C+m*u, T+m*b
        assert start < stride and start+end*stride < D**3//4
        return start, stride

    def labels(row, column):
        start, stride = values(row, column)
        return [start+(offset+i*R)*stride for i in range(n)]

    def good(row, column):
        seq = labels(row, column)
        if sum(fmpz(label).is_prime() for label in seq) != 1:
            return False
        return sum(map(divisor_mark, seq)) == 1

    def orientation(seed, flag):
        pairs = []
        for j, (p, modulus) in enumerate(zip((5, 7), moduli)):
            target = p*(2 if p == 5 else 3) if raw else 0
            assert not raw or pow(target//p, (p-1)//2, p) == p-1
            first = (C+m*seed) % modulus
            second = (first+1) % modulus
            if flag >> j & 1:
                first, second = second, first
            low = (first-C)*pow(m, -1, modulus) % modulus
            high = (target-second-m*side)*pow(m*K, -1, modulus) % modulus
            b = 2200+seed
            slope = -(T+m*(b+side))*pow(m*K, -1, modulus) % modulus
            pairs.append((low, high, slope))
        low, high, slope = [crt(residues, moduli) for residues in zip(*pairs)]
        for u_low in range(low, side, M):
            row = (u_low, 2200+seed)
            for column in product(range(high, side, M), range(slope, side, M)):
                if good(row, column):
                    return row, column
        return None

    for seed in range(200):
        chosen = [orientation(seed, flag) for flag in range(4)]
        if all(chosen):
            break
    assert all(chosen), (height, k, offset, n, raw)
    degrees = {}
    for i, (row, _) in enumerate(chosen):
        for j, (_, column) in enumerate(chosen):
            seq = labels(row, column)
            start, stride = values(row, column)
            screened = gcd(start, stride) == 1
            prime_count = sum(fmpz(label).is_prime() for label in seq)
            marks = sum(map(divisor_mark, seq))
            assert prime_count == int(i == j)
            assert screened == (i == j)
            assert (marks if raw or screened else 0) == int(i == j)
            if i != j:
                for bit, p in enumerate((5, 7)):
                    if (i ^ j) >> bit & 1:
                        modulus = p*p if raw else p
                        target = p*(2 if p == 5 else 3) if raw else 0
                        assert stride % modulus == 0 and start % modulus == target
            actual = ((seq[-1]-7)//24, R*stride//24)
            baseline = ((C+m*side+end*(T+m*side)-7)//24, R*(T+m*side)//24)
            low = (D//8*(row[0]+end*row[1]), D//8*R*row[1])
            high = (column[0]+end*column[1], R*column[1])
            carry = tuple((x % cut+y)//cut for x, y in zip(baseline, low))
            assert max(carry) <= 1
            stats["ignored carry"] += any(carry)
            assert actual == tuple(x+y+cut*z for x, y, z in zip(baseline, low, high))
            degrees[i, j] = tuple(divmod(x, cut) for x in actual)
            stats["labels"] += n
            stats["cells"] += 1
    # Retain the largest carry class. High words of both degrees depend only on the column.
    groups = Counter(tuple(x[0] for x in degrees[i, 0]) for i in range(4))
    key, size = groups.most_common(1)[0]
    kept = [i for i in range(4) if tuple(x[0] for x in degrees[i, 0]) == key]
    for i, j in product(kept, repeat=2):
        assert all(x[0] == y[0] and x[1] == z[1] for x, y, z in
                   zip(degrees[i, j], degrees[j, j], degrees[i, i]))
    stats["retained"] += size
    stats["minors"] += 1


if __name__ == "__main__":
    production()
    graph_checks()
    residue_law()
    for heights in ((19, 20), (21, 23)):
        counts = Counter()
        for d, raw in product(heights, (False, True)):
            for configuration in ((0, 0, 1), (1, 0, 4), (1, 1, 3)):
                miniature(d, *configuration, raw, counts)
        print("Heights", heights, dict(counts))
        assert counts["ignored carry"]
