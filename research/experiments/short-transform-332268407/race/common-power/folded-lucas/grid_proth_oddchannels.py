"""Check odd multisections of the binomial row for Proth candidates."""
from collections import Counter
from fractions import Fraction
from itertools import islice
from math import log2
from time import process_time

from flint import ctx, fmpz, nmod_poly

from proth_eta_band34 import COUNT, EXPONENT, LIVE, mask34, records
from proth_eta_wide import AVAILABLE, prime_prefix


def walk_check(n, d, folded):
    """Compare exact cyclic sums with independent walks for the short rows."""
    row = [0]*(2*d)
    c = 1
    for j in range(n+1):
        row[j % (2*d)] += c
        c = c*(n-j)//(j+1)
    assert all(folded[j] == a % (n+1) for j, a in enumerate(row))
    if n > 512:
        return
    walk = [0]*(2*d+1)
    walk[d] = 1
    for _ in range(n):
        walk = [0]+[walk[j-1]+walk[j+1] for j in range(1, 2*d)]+[0]
    sign = (-1)**(n//(2*d))
    for j in range(1, d//2, 2):
        assert row[j]-row[j+d] == sign*walk[d+2*j]
        assert walk[d+2*j] >= 1 << (n//2-j)


def small():
    totals = Counter()
    direct = walks = 0
    for r in range(3, 8):
        d = 1 << r
        for h in range(1, d//2, 2):
            for m in range(r+1, r+28):
                n = h << m
                modulus = n+1
                x = nmod_poly([0, 1], modulus)
                row = pow(1+x, n, x**(2*d)-1)
                if n < 3500:
                    walk_check(n, d, row)
                    direct += 1
                    walks += n <= 512
                diffs = [int(row[j]-row[j+d]) for j in range(1, d, 2)]
                assert all((a+b) % modulus == 0 for a, b in zip(diffs, reversed(diffs)))
                prime = bool(fmpz(modulus).is_prime())
                constant = all(row[j] == row[1] for j in range(1, 2*d, 2))
                paired = not any(diffs)
                if prime:
                    assert constant and row[1] == pow(2*d, -1, modulus)
                if not prime:
                    for p, _ in fmpz(modulus).factor():
                        q = int(p)
                        assert q % d in (1, d-1) or any(a % q for a in diffs)
                        if d > 2*h+2 and q % (2*d) != 1:
                            assert any(int(row[j]-row[1]) % q for j in range(1, 2*d, 2))
                totals[prime, constant, paired] += 1
    assert totals == {(True, True, True): 218, (False, False, False): 1456}
    assert direct == 106
    print("Prime, all odd equal, paired equal", totals)
    print("Exact folded rows, walk checks", direct, walks)


def examples():
    # One coefficient can vanish on a composite. The complete list need not.
    for modulus, d, expected in ((33, 8, [14, 0]), (197633, 32, [0, 65792])):
        assert not fmpz(modulus).is_prime()
        x = nmod_poly([0, 1], modulus)
        row = pow(1+x, modulus-1, x**d+1)
        assert [row[1], row[3]] == expected
    # At D=2h+2 the theorem for individual prime divisors needs its strict bound.
    x = nmod_poly([0, 1], 7)
    row = pow(1+x, 48, x**16-1)
    assert all(row[j] == row[1] for j in range(1, 16, 2))


def pell(index, q):
    """Coefficient of sqrt(2) in (1+sqrt(2))**index modulo q."""
    a, b = 1, 0
    for bit in bin(index)[2:]:
        a, b = (a*a+2*b*b) % q, 2*a*b % q
        if bit == "1":
            a, b = (a+2*b) % q, (a+b) % q
    return b


def archived():
    sample = list(islice(records(), 0, None, 113))
    positions = set()
    for j, q in sample:
        assert fmpz(q).is_prime() and (1 << 31) < q < (1 << 34)
        assert (1+(2+3*j)*pow(2, EXPONENT, q)) % q == 0
        positions.add(j)
    assert len(sample) == 4298
    print("Saved records and distinct labels", len(sample), len(positions))
    for d in (4, 8, 16):
        hits = 0
        for j, q in sample:
            degree = 1
            while pow(q, degree, 2*d) != 1:
                degree *= 2
            period = q**degree-1
            h = 2+3*j
            exponent = pow(2, EXPONENT, period)*h % period
            x = nmod_poly([0, 1], q)
            residue = pow(1+x, exponent, x**d+1)
            if d == 4:
                half = pow(2, EXPONENT-1, q*q-1)*h % (q*q-1)
                quarter = pow(2, EXPONENT-2, q-1)*h % (q-1)
                assert residue[1] == pow(2, quarter, q)*pell(half, q) % q
            hits += residue[1] != 0
        assert hits == len(sample)
        print("D, failed first comparisons modulo supplied q", d, hits)


def extension_check():
    counts = Counter()
    for q in range(5, 1200, 2):
        if not fmpz(q).is_prime() or pow(3, (q-1)//2, q) == 1:
            continue
        x = nmod_poly([0, 1], q)
        if q % 4 == 1:
            polynomial = x**16-3
        elif q % 24 == 7:
            polynomial = (x**16-1)**2-3
        else:
            assert q % 24 == 19
            polynomial = (x**16-1)**2-2
        factors = polynomial.factor()[1]
        assert len(factors) == 1 and factors[0][0] == polynomial
        counts[q % 24] += 1
    print("Extension checks by residue modulo 24", counts)


def full_parameters():
    assert EXPONENT == 332_192_807 and COUNT == 1 << 26
    assert LIVE == 4_798_678 and 2+3*(COUNT-1) < 1 << 28
    mask = mask34()
    assert int.from_bytes(mask, "little").bit_count() == LIVE
    # EXPONENT is 2 mod 3. Thus N-1 is a cube exactly when h=2*c^3.
    assert EXPONENT % 3 == 2
    for c in range(1, 512):
        h = 2*c**3
        if h % 3 == 2:
            j = (h-2)//3
            if j < COUNT:
                assert not (mask[j//8] >> (j % 8)) & 1
    r, length = 83_065_263, 1218
    for v in range(28):
        m, b = EXPONENT+v, 28-v
        assert 3*r <= m
        assert 4*r-m >= 6+(2*length+1)*b
        assert length*(4*r-m-1-2*b) >= m-3*r+b+2
    assert r > 30 and r+1 < EXPONENT
    blocks = (r-2+407)//408
    risk = LIVE*Fraction(blocks*((1 << 408)-1), 1 << 544)
    assert risk < Fraction(1, 1 << 96)
    print("Blocks, shared random bytes, log2 union bound",
          blocks, blocks*68, log2(risk))
    size = 3_840_000
    assert prime_prefix(size)-risk > Fraction(1, 2)
    print("Modeled batch, seconds per input", size, AVAILABLE/size)
    # Starting from log-height at most EXPONENT+28.
    min_depth = EXPONENT-29
    assert (EXPONENT+29).bit_length() == 29
    print("Exact arithmetic lower bound in layers", min_depth)
    cost = size*EXPONENT*EXPONENT/(8*320e9*365*86400)
    print("One full-width write per binary square, years", cost)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    small()
    examples()
    archived()
    extension_check()
    full_parameters()
    print("CPU seconds", process_time()-start)
