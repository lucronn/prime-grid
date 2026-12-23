"""Translate the signed strip from N+1 to N-1 while retaining a prime screen."""
from math import gcd, isqrt, prod
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz

from grid_record_level7_predict import LAST, WIDTH, pixels
from grid_sphere_lucas import candidate as original
from grid_sphere_lucas import certify as lucas
from grid_strip_holdout import small_primes
from grid_translate_family import B, E, J, R

CUTOFF = 110_000_000


def negative_inverse_power(p, exponent):
    """Return -2^(-exponent) modulo odd p by lifting the reciprocal of p."""
    if exponent > 4*p.bit_length():
        return -pow(fmpz(2), -exponent, p) % p
    widths = [exponent]
    while widths[-1] > 64:
        widths.append((widths[-1]+1)//2)
    bits = widths.pop()
    reciprocal = pow(p, -1, fmpz(1) << bits)
    for width in reversed(widths):
        # p*x = 1+2^bits*error. Subtract x*error from the high block.
        high_mask = (fmpz(1) << (width-bits))-1
        high_p = p if width >= p.bit_length() else p & ((fmpz(1) << width)-1)
        error = ((high_p*reciprocal) >> bits) & high_mask
        correction = (-error*reciprocal) & high_mask
        reciprocal += correction << bits
        bits = width
    numerator = p*reciprocal-1
    assert (numerator & ((fmpz(1) << exponent)-1)) == 0
    return numerator >> exponent


def band(r, b, cutoff):
    """Return the first positive coefficient and the primorial step as integers."""
    if b < 1 or r < 2*b+9 or cutoff < 5:
        raise ValueError("Invalid strip parameters or trial cutoff")
    shift = r+2*b+6
    step = fmpz.primorial_ui(cutoff)
    p = step//6
    base = negative_inverse_power(p, shift-1)
    residue = -pow(2, shift, 3) % 3
    for _ in range(6):
        if base % 2 and base % 3 == residue:
            assert 0 < base < step
            return int(base), int(step)
        base += p
    raise AssertionError("No CRT representative")


def coefficient(r, b, cutoff, index=0):
    """Select the requested band, starting with index zero."""
    base, step = band(r, b, cutoff)
    c = base+index*step
    if c <= 0 or c.bit_length() > r-2*b-7:
        raise ValueError("Coefficient outside the height bound")
    return c


def candidate(r, b, j, c):
    """N' = N+2+C·2^(r+2b+6), with the sign change at three."""
    shift = r+2*b+6
    if r < 2*b+9 or c <= 0 or not c % 2 or c.bit_length() > r-2*b-7:
        raise ValueError("Invalid coefficient or height")
    if (c*pow(2, shift, 3)+1) % 3:
        raise ValueError("Coefficient must give a nonresidue at three")
    return original(r, b, j)+2+(c << shift)


def certify(r, b, j, c):
    n = candidate(r, b, j, c)
    return euler_residue(n) == n-1


def euler_residue(n):
    """Base three, a single square per remaining bit and no full mixed products."""
    exponent = n//2
    length = exponent.bit_length()
    value = 3
    for index, byte in enumerate(exponent.to_bytes((length+7)//8, "big")):
        bits = 8 if index else (length-1) % 8
        for pos in reversed(range(bits)):
            value = value*value % n
            if byte >> pos & 1:
                # The next square reduces this possibly noncanonical value.
                value += value << 1
    assert not exponent % 2
    return value


def controls():
    counts = [0, 0, 0]
    for r, b, cutoff in ((30, 3, 11), (61, 4, 23), (105, 5, 53), (201, 7, 109)):
        p = prod(small_primes(cutoff))
        base, step = band(r, b, cutoff)
        assert step == p
        radius = isqrt(2 << (2*b))
        for index in range(9):
            c = coefficient(r, b, cutoff, index)
            assert c == base+index*p
            assert ((c << (r+2*b+6))+2) % (p//6) == 0
            for j in range(-radius | 1, radius+1, 2):
                if (1+(j << r)) % 3 == 0:
                    continue
                n = candidate(r, b, j, c)
                before = original(r, b, j)
                assert gcd(n, p) == gcd(before, p) and n % 24 == 17
                assert (n-1) % (1 << (r+1)) == 0
                h = (n-1) >> (r+1)
                assert h % 2 and (h+j) % (1 << (2*b+6)) == 1 << (2*b+5)
                assert euler_residue(n) == pow(3, n//2, n)
                prime = bool(fmpz(n).is_prime())
                assert certify(r, b, j, c) == prime
                counts[0] += 1
                counts[1] += gcd(n, p) == 1
                counts[2] += prime
    print("Reduced labels, survivors and primes", *counts)


def timings():
    """Compare the two Python implementations on small trial survivors."""
    for r, cutoff in ((1023, 620), (2047, 1300)):
        c, step = band(r, B, cutoff)
        j = next(i for i in range(-J, -J+1024, 2)
                 if (1+(i << r)) % 3 and gcd(original(r, B, i), step) == 1)
        old, rotated = [], []
        for _ in range(5):
            start = process_time()
            lucas(r, B, j)
            middle = process_time()
            certify(r, B, j, c)
            old.append(middle-start)
            rotated.append(process_time()-middle)
        print("Height r, index, Lucas and base-three median CPU ms", r, j,
              round(1000*median(old), 3), round(1000*median(rotated), 3))


def survival(free):
    """Bound the total strikes above the guaranteed common CRT cutoff."""
    size = 12_266_645
    low, high = arb(CUTOFF).log(), arb(4*J).log()
    mass = ((high+1/(5*high))/(low-1/(5*low))).log()
    assert mass < arb("0.1003044") and mass*size/4 < 307_600
    assert CUTOFF*4 > 2*J
    degree = 9000
    assert degree*30 < free and 4*J < 1 << 30
    threshold = (size-11_000_000)//4
    ratio = arb(307_600)**2/(threshold*(threshold-degree+1))
    log_failure = 1+(degree//2)*ratio.log()/arb(2).log()
    assert log_failure < -188
    print("Reciprocal sum bound, log2 failure upper bound", mass, log_failure)


def diagonal(base, step):
    """Transfer an additional prime progression or force it onto one position."""
    first = next(p for p in range(CUTOFF+1, CUTOFF+100, 2) if fmpz(p).is_prime())
    y, x = divmod(LAST-first, WIDTH)
    labels = [first+(WIDTH+1)*i for i in range(min(x, y)+1)]
    flags = pixels(labels)
    primes = [p for p in labels if flags[p]]
    assert primes == [p for p in labels if fmpz(p).is_prime()]
    assert (first, x, y) == (110_000_017, 15_186, 13_026)
    modulus = fmpz(prod(primes))
    u = pow(fmpz(2), R, modulus)
    scale = (u << (2*B+6)) % modulus
    offset = (2+scale*base) % modulus
    increment = scale*step % modulus
    inverse = pow(increment, -1, modulus)
    j = -189_812_517  # First saved survivor in the class 3 modulo 12.
    source = (pow(fmpz(2), E, modulus)-(1+u*j)**2) % modulus
    assert gcd(source, modulus) == 1
    transfer = -offset*inverse % modulus
    reject = -(offset+source)*inverse % modulus
    assert transfer != reject
    for index, n in ((transfer, 0), (reject, source)):
        assert index.bit_length()+step.bit_length() <= R-2*B-7
        assert (n+offset+increment*index) % modulus == 0
    print("Viewer diagonal, pixels, primes and product bits", len(labels), len(primes),
          modulus.bit_length())
    print("Two indices modulo the first prime", transfer % first, reject % first)


def full_band():
    start = process_time()
    base, step = band(R, B, CUTOFF)
    print("Full coefficient construction CPU seconds", round(process_time()-start, 3))
    free = R-2*B-7-step.bit_length()
    assert (base.bit_length(), step.bit_length(), free) == (158_689_625, 158_689_626, 7_406_706)
    assert base % (1 << 64) == 0x55f65405303ea977
    assert E == 2*R+2*B+1 and J == isqrt(2 << (2*B))
    assert E-2 == 332_192_839 and E-2-R == 166_096_446
    for p in (3, 5, 7, 17, 257, 65537, 6700417, 33554473):
        assert fmpz(p).is_prime() and step % p == 0
        assert (base*pow(2, R+2*B+6, p)+(1 if p == 3 else 2)) % p == 0
    print("Coefficient and step bits, log2 guaranteed bands", base.bit_length(),
          step.bit_length(), free)
    survival(free)
    diagonal(base, step)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 120
    start = process_time()
    controls()
    timings()
    full_band()
    print("CPU seconds excluding Node", round(process_time()-start, 3))
