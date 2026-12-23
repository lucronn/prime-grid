"""Binary inverse sums, canonical derivative and finite-frequency access cost."""

from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz


def polynomials(n):
    """Represent binary polynomials by their occupied exponents."""
    unit, raw = set(), set()
    carry = [0, 0]
    for x in range(1, n):
        d = gcd(x, n)
        if isqrt(d)**2 != d:
            continue
        inverse = d*pow(x//d, -1, n//d)
        overflow, term = divmod(x+inverse, n)
        raw.symmetric_difference_update((term,))
        carry[1] ^= overflow
        if d == 1:
            unit.symmetric_difference_update((term,))
            carry[0] ^= overflow
    for j, support in enumerate((unit, raw)):
        assert support == {n-x for x in support}
        assert sum(support) % 2 == carry[j]
    return unit, raw


def positive_norms(n):
    count = 0
    for b in range(1, isqrt((n-1)//2)+1):
        x2 = n-2*b*b
        count += isqrt(x2)**2 == x2
    return count


def small():
    cases = different = 0
    for n in range(9, 4096, 8):
        if isqrt(n)**2 == n:
            continue
        u, r = polynomials(n)
        assert sum(r) % 2 == positive_norms(n) % 2
        assert sum(u) % 2 == (len(fmpz(n).factor()) == 1)
        cases += 1
        different += sum(r) % 2 != sum(u) % 2
    print("Small nonsquares, differing bits", cases, different)
    for n in (233, 929, 3713, 14849, 45473, 425, 17**3):
        u, r = polynomials(n)
        a = positive_norms(n)
        assert sum(r) % 2 == a % 2
        print("N, A, unit bit, raw bit", n, a, sum(u) % 2, sum(r) % 2)


def powers():
    """The residue of X has period 4095 modulo X^12 + X^6 + X^4 + X + 1."""
    table = [1]
    for _ in range(4095):
        x = table[-1] << 1
        table.append(x ^ 0x1053 if x >= 4096 else x)
    assert table[-1] == 1 and len(set(table)) == 4095
    return table


def fourier():
    table = powers()
    total = rejected = moduli = 0
    for n in range(3, 4096, 2):
        if 4095 % n:
            continue
        moduli += 1
        roots = table[::4095//n]
        unit, raw = polynomials(n)
        expected = {2*x % n for x in range(n) if x*x % n == 1}
        assert expected == unit
        visiting = set()
        for index, poly in enumerate((unit, raw)):
            half = 0
            for t in range(1, n):
                value = 0
                for degree in poly:
                    value ^= roots[t*degree % n]
                if t <= n//2:
                    half ^= value
                if index == 0 and gcd(t, n) == 1:
                    total += 1
                    if value != roots[2*t % n] ^ roots[-2*t % n]:
                        rejected += 1
                    else:
                        visiting.add(t)
            assert half == sum(poly) % 2
        factors = fmpz(n).factor()
        pp = [int(p)**e for p, e in factors]
        if len(pp) == 1:
            assert len(visiting) == n-n//int(factors[0][0])
        else:
            assert len(visiting) < n//max(pp)
            for d in pp:
                assert len({t % (n//d) for t in visiting}) == len(visiting)
    print("Moduli, unit frequencies, rejected", moduli, total, rejected)


def access():
    # For the symmetric transform over F_2, verify M^2=I using its four phases.
    table = powers()
    checked = 0
    for n in (3, 5, 7, 9, 13, 15, 21, 35, 39, 45, 63, 65, 91, 105):
        roots = table[::4095//n]
        grid = range(1, n//2+1)
        for i in grid:
            for j in grid:
                value = 0
                for t in grid:
                    for k in (i+j, i-j, j-i, -i-j):
                        value ^= roots[t*k % n]
                assert value == int(i == j)
                checked += 1
    print("Transform entries", checked)
    M = 332_192_807
    assert 29*(3073+6*((1 << 26)-1))**2 < 1 << 63
    degree = M*(1+M//63)
    print("Minimum binary degree and bytes", degree, (degree+7)//8)
    print("Two shared rounds union bound", 13_886_957/2**48)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    small()
    fourier()
    access()
    print("Internal CPU", round(process_time()-start, 6))
