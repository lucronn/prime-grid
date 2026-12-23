"""A split -7 norm family with one fixed rational point and no cofactor scalar."""
from math import gcd
from time import process_time

from flint import arb, ctx, fmpz

from cm_order import Curve, ONE, coefficients
from grid_record_level7_predict import pixels
from grid_strip_holdout import small_primes

LEVEL = 332_192_831
CUTOFF = 401


def candidate(level, b):
    """Write 1 + 2^b lambda^(level-2b) as real + imag*sqrt(-7)."""
    if level % 24 != 23 or b < 3 or 2*b >= level or b % 4 not in (0, 3):
        raise ValueError("Expected level = 23 mod 24 and 3 <= b < level/2, b = 0 or 3 mod 4")
    c, d = coefficients(level-2*b)
    real = 1 + ((2*c+d) << (b-1))
    imag = d << (b-1)
    n = (1 << level) + 2*real-1
    assert real*real+7*imag*imag == n and imag != 0
    assert real % 7 == 3 and n % 3 == 2 and n % 8 == 1
    return n, real, imag


def fixed_point(n, root, b, m):
    """Abscissa path for the single point (-5,4) on -3y²=x³-35x-98."""
    lam = (1+root)*pow(2, -1, n) % n
    # Rational doublings in coordinate x-7.
    u, v = -12, 1
    for _ in range(b-1):
        uu = u*u % n
        vv = 112*(v*v % n)
        uv = u*v % n
        u = (uu-vv)**2 % n
        v = 4*uv*(uu+21*uv+vv) % n
    # Switch to (x-(lambda-4))/(5-3 lambda), then use the degree-two map.
    lv = lam*v % n
    u, v = (u+11*v-lv) % n, (5*v-3*lv) % n
    for _ in range(m-1):
        u, v = (u-v)**2 % n, (lam-2)*(u*v % n) % n
    return (u+v) % n == 0 and gcd(v, n) == 1


def test_label(level, b):
    """Test a checked member of the family."""
    n, real, imag = candidate(level, b)
    if gcd(imag, n) != 1:
        return False
    root = -real*pow(imag, -1, n) % n
    return fixed_point(n, root, b, level-2*b)


def reference(n, root, b, m):
    """Use the earlier CM maps in the original x coordinate, including the last step."""
    direct = Curve(n, root)
    conjugate = Curve(n, -root)
    x, z = (-5, 0), ONE
    for _ in range(b-1):
        x, z = conjugate.x_step(x, z)
        x, z = direct.x_step(x, z)
    for _ in range(m):
        x, z = direct.x_step(x, z)
    return x == direct.scale(7, z) and gcd(z[0], n) == 1


def trace_mod(exponent, p):
    """Trace of lambda^exponent via a binary addition chain modulo a small prime."""
    c, d = 1, 0
    for bit in bin(exponent)[2:]:
        c, d = (c*c-2*d*d) % p, d*(2*c+d) % p
        if bit == "1":
            c, d = -2*d % p, (c+d) % p
    return (2*c+d) % p


def label_mod(level, b, p):
    return (1+pow(2, level, p)+pow(2, b, p)*trace_mod(level-2*b, p)) % p


def strikes(p):
    """List forbidden b classes for a split viewer prime p by the trace recurrence."""
    constant = (1+pow(2, LEVEL, p)) % p
    first = trace_mod(LEVEL, p)
    second = 2*trace_mod(LEVEL-2, p) % p
    x, y = first, second
    coefficient = -3*pow(2, -1, p) % p
    hits = []
    for b in range(p-1):
        if (constant+x) % p == 0:
            assert label_mod(LEVEL, b, p) == 0
            hits.append(b)
        x, y = y, (coefficient*y-x) % p
    assert (x, y) == (first, second)
    return hits


def screen():
    """Count the entire b range in short blocks. No prize-size modulus is formed."""
    assert fmpz(LEVEL).is_prime() and LEVEL % 24 == 23
    lower = (LEVEL-1)*arb(2).log()/arb(10).log()
    upper = (LEVEL+1)*arb(2).log()/arb(10).log()
    assert lower > 100_000_006 and upper < 100_000_007
    stop = LEVEL//2+1
    total = sum(len(range(i, stop, 4)) for i in (3, 4))
    assert total == 83_048_207
    primes = [p for p in small_primes(CUTOFF) if p > 2]
    split = [p for p in primes if p % 7 in (1, 2, 4)]
    assert all(pixels(primes).values())
    table = {p: strikes(p) for p in split}
    assert table[11] == [4, 7] and table[23] == [5, 9, 16, 20]
    for b in (3, 4, 7, 8, 11, 12, 16, 19, 20, 23, stop-1, stop-4):
        actual = [p for p in primes if label_mod(LEVEL, b, p) == 0]
        assert actual == [p for p in split if b % (p-1) in table[p]]
    block = 1 << 20
    survivors = 0
    for start in range(0, stop, block):
        length = min(block, stop-start)
        mask = bytearray(length)
        if start == 0:
            mask[0] = 1
        for p, classes in table.items():
            step = p-1
            for residue in classes:
                offset = (residue-start) % step
                mask[offset::step] = bytes([1])*len(range(offset, length, step))
        survivors += mask[::4].count(0)+mask[3::4].count(0)
    assert (len(primes), len(split), survivors) == (78, 36, 33_677_010)
    print("Labels, odd viewer primes, split primes, survivors", total, len(primes),
          len(split), survivors)
    print("Modular products excluding setup", 3*LEVEL-LEVEL//2-7, 3*LEVEL-3-7)


def controls():
    checked = primes = reference_checks = nonunits = 0
    first = None
    for level in range(23, 336, 24):
        for b in range(3, level//2+1):
            if b % 4 not in (3, 0):
                continue
            n, real, imag = candidate(level, b)
            prime = bool(fmpz(n).is_prime())
            assert test_label(level, b) == prime
            checked += 1
            if gcd(imag, n) != 1:
                nonunits += 1
                continue
            root = -real*pow(imag, -1, n) % n
            if prime:
                primes += 1
                first = first or (level, b, n)
                assert pow(root, (n-1)//2, n) == n-1
                assert pow(-3, (n-1)//2, n) == n-1
                assert not fixed_point(n, -root, b, level-2*b)
            if level <= 95 or prime:
                assert reference(n, root, b, level-2*b) == prime
                reference_checks += 1
    assert (checked, primes, nonunits, reference_checks) == (616, 22, 6, 73)
    assert first == (23, 8, 8_385_281)
    print("Reduced labels, primes, nonunits, reference checks", checked, primes,
          nonunits, reference_checks)
    print("First positive control", first)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    started = process_time()
    controls()
    screen()
    print("CPU seconds", process_time()-started)
