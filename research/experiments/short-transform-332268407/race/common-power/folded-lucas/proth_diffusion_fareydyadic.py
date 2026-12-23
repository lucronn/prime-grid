"""Closed dyadic walk probabilities, tested against actual integer displacements."""

from collections import Counter
from time import process_time

from proth_diffusion_fareybreak import direct, kernel

U = 166_096_403


def corrections(j, residue):
    """Coefficients c,d for sum W(a) sign(a) = (c*2^(j-2)+d)/29."""
    assert j >= 5
    # r = L mod 2^(j+1), measured in units of 2^(j-2)/29.
    r = 29*(residue % 8)
    inverse = pow(2, 2-j, 29)
    signs = (0, 1, 0, 0, 0, -1, 0, 0) if j % 2 else (1, 0, 1, 0, -1, 0, -1, 0)
    c = d = 0
    for odd in (0, 1):
        for m in range(8):
            # a=(z*2^(j-2)-odd)/29 in [0,2^(j+1)).
            if odd:
                z = m+8*((inverse-m)*pow(8, -1, 29) % 29)
                sign = signs[5*m % 8]
            else:
                z = 29*m
                sign = signs[-m % 8]
            for p, q in ((r-z, odd), (r+z-232, -odd)):
                if p > 0 or (p == 0 and q > 0):
                    c += p*sign
                    d += q*sign
    return c, d


def marginal(u, s, k):
    """Return 2^k times the return probability, scaled by L²."""
    assert 7 <= u and 1 <= k <= u and s % 2
    length = s << (u-2)
    total = length**2
    for j in range(u-2, k+1):
        c, d = corrections(j, s << (u-j))
        delta, rem = divmod((c << (j-2))+d, 29)
        assert not rem
        total += delta << ((j-1)//2)
    return total


def verify():
    # Literal b and a displacements, with layers recorded separately.
    checks = layers = literal = 0
    for u in range(7, 17):
        for s in (1, 3, 5, 7):
            length = s << (u-2)
            for k in range(2, u+1):
                q = 1 << k
                total, cross = direct(u, s, k)
                assert cross == 0
                assert total*q == 4*length**2*marginal(u, s, k)
                checks += 1
    for u, s in ((7, 1), (8, 3), (9, 1), (10, 1), (12, 1)):
        length = s << (u-2)
        width = 2*length
        max_layer = (u-6)//2
        for k in range(1, u+max_layer+2):
            q = 1 << k
            by_a = Counter()
            for a in range(1-length, length):
                by_a[kernel(a) % q] += length-abs(a)
            counts = Counter()
            for b in range(1-width, width):
                j = b+width
                t = (j & -j).bit_length()-1
                counts[t] += (width-abs(b))*by_a[(width**2-j*j) % q]
            if k <= u:
                assert q*sum(counts.values()) == 4*length**2*marginal(u, s, k)
                literal += 1
            for t in range(max_layer+1):
                if k <= u+t:
                    assert (counts[t] << (k+t+1)) == 4*length**4
                    layers += 1
    print("Period sweeps, displacement comparisons, layers", checks, literal, layers)


def target():
    # With A=2^(u-2) the cumulative increments are 2^((u-3)/2)*(c*A+d)/29.
    assert U % 28 == 11
    for s in (1, 3, 5, 7):
        c = d = 0
        rows = []
        for j in range(U-2, U+1):
            a, b = corrections(j, s << (U-j))
            assert (a*pow(2, j-2, 29)+b) % 29 == 0
            scale = 2**((j-1)//2-(U-3)//2)
            assert a % 2**(U-j) == 0
            c += a*scale//2**(U-j)
            d += b*scale
            rows.append((c, d))
        expected = 98 if s in (1, 7) else 330
        assert rows == [(-6, -2), (46, -4), (expected, -6)]
        print("s mod 8, three cumulative corrections", s, rows)
    assert 330*2**19 < 29*3073**2
    assert (U-1)//2+19 == 83_048_220
    assert (U-6)//2 == 83_048_198


if __name__ == "__main__":
    start = process_time()
    verify()
    target()
    print("CPU seconds", process_time()-start)
