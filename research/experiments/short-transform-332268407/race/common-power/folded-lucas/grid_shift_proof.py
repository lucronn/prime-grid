"""Check proof conditions, a large composite raw hit, and two equal-shift labels."""
from math import gcd, isqrt
from time import process_time

from flint import arb, ctx, fmpz

from grid_order_orbit import lift
from grid_translate_family import E, R


MASK = 81101
STEP = 1 << 13
LOW = STEP << MASK.bit_length()


def assignments():
    bits = MASK
    while bits:
        yield bits
        bits = (bits - 1) & MASK
    yield 0


def root(e, factor):
    """Lift the 1 mod 3 square root of 2^e-1 modulo a power of three."""
    u, modulus = 1, 3
    while modulus < factor:
        modulus = min(factor, modulus*modulus)
        err = pow(2, e, modulus) - 1 - u*u
        u = (u + err * pow(2*u, -1, modulus)) % modulus
    assert (u*u + 1 - pow(2, e, factor)) % factor == 0
    return u


def join(u, factor, low):
    """Least nonnegative joint solution modulo factor and LOW."""
    return u + factor * ((low-u)*pow(factor, -1, LOW) % LOW)


def certify(n, factor, base):
    """A sufficient test for odd n using a power of three in n-1."""
    assert n % 2 and factor >= 3 and factor*factor < n < factor**3
    a, rem = divmod(n-1, factor)
    assert rem == 0
    q, s = divmod(a, factor)
    disc = s*s - 4*q
    if disc >= 0 and isqrt(disc)**2 == disc:
        return False
    t = pow(fmpz(base), (n-1)//3, fmpz(n))
    return (t*t+t+1) % n == 0


def controls():
    e, r, factor = 393, 188, 3**83
    u = root(e, factor)
    proofs = {3: [], 2: []}
    primes = []
    for bits in assignments():
        residue = join(u, factor, 1 + STEP*bits)
        z = (1 << r) + (residue - (1 << r)) % (factor*LOW)
        assert 1 << r <= z < 2 << r and z % LOW == 1 + STEP*bits
        n = (1 << e) - z*z
        assert n % 24 == 7
        prime = fmpz(n).is_prime()
        if prime:
            primes.append(bits)
        for base in proofs:
            if certify(n, factor, base):
                assert prime
                proofs[base].append(bits)
                break
    assert sorted(primes) == sorted(proofs[3] + proofs[2])
    assert len(proofs[3]) == 8 and len(proofs[2]) == 3
    print("393-bit candidates, primes, assignments by proving base",
          len(set(assignments())), len(primes), proofs)


def bounds():
    assert LOW == 1 << 30 and len(set(assignments())) == 1024
    assert E-2 == 11*2389*12641
    valuations = []
    for bits in assignments():
        if bits:
            v = 13 + (bits & -bits).bit_length()
            z = 1 + bits*STEP
            assert ((1-z*z) % (1 << (v+1))) == 1 << v
            valuations.append(v)
    assert max(valuations) == 30 and valuations.count(14) == 512
    assert R+1-max(valuations) == 166_096_364
    log_factor = 69_863_450 * arb(3).log()/arb(2).log()
    assert 2*log_factor < E-1 and E < 3*log_factor
    assert 2*R+2 < E-1 and R-30-log_factor > 55_365_414
    decimal = arb(2).log()/arb(10).log()
    assert (E-1)*decimal > 100_000_009 and E*decimal < 100_000_010
    print("Nonzero masks, range of v2(n+1), log2 of 3^69863450",
          len(valuations), min(valuations), max(valuations), log_factor)


def large_composite():
    d = 2389
    k, rem = divmod(E-2, d)
    assert rem == 0 and k == 139051
    low = pow(1 + STEP*MASK, pow(k, -1, LOW//4), LOW)
    assert low == 117235713
    factor = 3**504
    x = join(root(d+2, factor), factor, low) + 315*factor*LOW
    p = (1 << (d+2)) - x*x
    assert x.bit_length() == 838 and p.bit_length() == 2391
    assert p % 24 == 7 and certify(p, factor, 3)
    assert gcd(k*x, p) == 1
    assert lift(x, d, k, LOW) == pow(x, k, LOW) == 1 + STEP*MASK
    # Bound the negative trace using sin(k*asin(x/2^((d+2)/2))).
    delta = (arb(x)/arb(2)**(arb(d+2)/2)).asin()
    assert k % 4 == 3 and 0 < delta < arb(2)**-356
    assert 0 < k*delta < arb(2)**(R-arb(E)/2) < 1
    print("Composite digits, label, shift & mask, prime part bits",
          100_000_010, -1, MASK, p.bit_length())


def same_shift():
    shift = 4_637_644_504_269
    q = 65537
    assert fmpz(q).is_prime() and q % 3 == 2 and fmpz(157).is_prime()
    center = 1 + STEP*shift
    assert center < 1 << 56 and center % LOW == 1 + STEP*MASK
    for label, scale in ((697, q), (1149, 1)):
        z = center + (label << 56)
        n = (1 << 159) - z*z
        p, rem = divmod(n, scale*scale)
        assert rem == 0 and p > q and p % 24 == 7 and fmpz(p).is_prime()
        assert label % 4 == 1 and n % 24 == 7
        # Recover the split prime representation independently by Cornacchia.
        a, x = p, int(fmpz(-3).sqrtmod(p))
        while x*x > p:
            a, x = x, a % x
        y = isqrt((p-x*x)//3)
        assert n == (scale*x)**2 + 3*(scale*y)**2
        assert gcd(scale*x, scale*y) == scale
        print("Same-shift label, coordinate gcd, prime part", label, scale, p)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 128
    started = process_time()
    bounds()
    controls()
    large_composite()
    same_shift()
    print("CPU seconds", round(process_time()-started, 4))
