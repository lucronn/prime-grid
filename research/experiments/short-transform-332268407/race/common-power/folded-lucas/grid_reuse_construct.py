"""Produce an elliptic prime witness using one short multiplier on M521-power norms."""
from hashlib import sha256
from math import ceil, gcd, log, log1p, prod
from time import process_time

from flint import arb, ctx, fmpz

from grid_strip_holdout import small_primes

S = 521
P = 2**S-1
EXPONENT = 318_803
STRIDE = 4*5*13*17*29
FIRST = 2**43//STRIDE+1
STOP = 2**44//STRIDE+1
LIMIT = 16_381


def production():
    assert fmpz(S).is_prime()
    ll = 4
    for _ in range(S-2):
        ll = (ll*ll-2) % P
    assert ll == 0 and P % 4 == 3
    assert S*EXPONENT == 166_096_363
    assert 2**43 < FIRST*STRIDE < (STOP-1)*STRIDE < 2**44
    assert STOP-FIRST == 68_622_976
    assert EXPONENT < 2**(S-1)
    lower = 2*(S*EXPONENT+42)
    upper = 2*(S*EXPONENT+44)
    assert 100_000_000*arb(10).log() < lower*arb(2).log()
    assert upper*arb(2).log() < 100_000_002*arb(10).log()
    assert P**2 > 2**1041
    print("Mersenne, exponent, label count, bit exponents, producer steps, verifier doubles",
          S, EXPONENT, STOP-FIRST, lower, upper, 44, S*EXPONENT)

    primes = tuple(small_primes(LIMIT))
    offsets = []
    for p in primes:
        step = STRIDE * pow(P, EXPONENT, p) % p
        if not step or p % 4 != 1:
            roots = []
        else:
            a = next(b for b in range(2, p) if pow(b, (p-1)//2, p) == p-1)
            t = pow(a, (p-1)//4, p)*pow(step, -1, p) % p
            roots = [t, p-t]
            assert t != p-t and all((1+(step*r)**2) % p == 0 for r in roots)
        if p <= 401:
            assert sorted(roots) == [r for r in range(p) if (1+(step*r)**2) % p == 0]
        offsets.extend((p, r) for r in roots)
    digest = sha256()
    total = 0
    primorial = prod(primes)
    value = STRIDE*pow(P, EXPONENT, primorial) % primorial
    block = 1 << 20
    for first in range(FIRST, STOP, block):
        length = min(block, STOP-first)
        kept = bytearray([1])*length
        for p, r in offsets:
            start = (r-first) % p
            kept[start::p] = bytes(len(range(start, length, p)))
        for pos in (0, length//2, length-1):
            assert kept[pos] == (gcd(1+(value*(first+pos))**2, primorial) == 1)
        total += kept.count(1)
        digest.update(kept)
    assert (len(offsets), total) == (1874, 26_098_836)
    assert digest.hexdigest() == "0dcf849c73faa968ce9b78dd975d52cb7590556c41886152935ef4d425087138"
    print("Strike classes, survivors, digest", len(offsets), total, digest.hexdigest())
    rate = prod(p/(p-1) for p in primes)/(332_192_812*log(2))
    trials = ceil(log(0.5)/log1p(-rate))
    assert trials == 9_225_778 < total
    print("Illustrative rate, trials for 50%, expected hits", rate, trials, rate*total)
    for products in (44*4+43*6, 8*S*EXPONENT):
        print("Products, reference years", products, products*trials*0.006689922/(365*86400))


def double_x(point, n):
    x, z = point
    a = ((x+z)*(x-z)) % n
    b = 2*x*z % n
    c = (a+b)**2 % n
    d = (a-b)**2 % n
    return (c+d) % n, (c-d) % n


def add_x(left, right, difference, n):
    """x(P+Q) from projective abscissas and the affine x(P-Q)."""
    x, z = left
    u, v = right
    m = x*u % n
    r = z*v % n
    t = (x+z)*(v-u) % n
    return (m+r)**2 % n, (t+m-r)**2*difference % n


def produce(n, k, seed):
    """A seed is an affine x-coordinate away from the points of order two."""
    left = (seed, 1)
    right = double_x(left, n)
    for bit in bin(k)[3:]:
        summed = add_x(left, right, seed, n)
        if bit == "0":
            left, right = double_x(left, n), summed
        else:
            left, right = summed, double_x(right, n)
    return left


def double_y(x, y, z, n):
    """Weighted coordinates x=X/Z, y=Y/Z² on a twist d y² = x³−x."""
    a, b = x*x % n, z*z % n
    c = (a+b) % n
    u = 2*x*z % n
    new_x = c*c % n
    new_z = 2*u*(a-b) % n
    new_y = (2*y*c % n)*(new_x-2*(u*u % n)) % n
    return new_x, new_y, new_z


def check(n, s, e, point):
    """Check a proposed full order witness. The caller supplies the verified family."""
    x0, z0 = point
    for i in range(e):
        x, y, z = x0, z0*z0 % n, z0
        for _ in range(s):
            x, y, z = double_y(x, y, z, n)
        left, right = x*z0 % n, x0*z % n
        square = z*z % n
        if i == e-1:
            return gcd(z, n) == 1 and left == right and y == square
        denom = (left-right)**2 % n
        delta = x0*((x0*x0-z0*z0) % n) % n
        x0 = (delta*((y+square)**2 % n) - (z*(left+right) % n)*denom) % n
        z0 = (z0*square % n)*denom % n
    return False


def affine_add(a, b, d, n):
    """Independent affine law for controls over prime fields."""
    if a is None:
        return b
    if b is None:
        return a
    x, y = a
    u, v = b
    if x != u:
        slope = (y-v)*pow(x-u, -1, n) % n
    elif (y+v) % n == 0:
        return None
    else:
        slope = (3*x*x-1)*pow(2*d*y, -1, n) % n
    w = (d*slope*slope-x-u) % n
    return w, (slope*(x-w)-y) % n


def affine_mul(point, k, d, n):
    out = None
    for bit in bin(k)[2:]:
        out = affine_add(out, out, d, n)
        if bit == "1":
            out = affine_add(out, point, d, n)
    return out


def independent(n, s, e, k, seed):
    d = (seed**3-seed) % n
    point = affine_mul((seed, 1), k, d, n)
    x, z = produce(n, k, seed)
    assert (z == 0) == (point is None)
    if point is not None:
        assert (x-z*point[0]) % n == 0
    p = 2**s-1
    penultimate = affine_mul(point, p**(e-1), d, n)
    good = penultimate is not None and affine_mul(penultimate, p, d, n) is None
    assert good == check(n, s, e, (x, z))
    return good


def exhaustive():
    for s, e, k in ((2, 2, 4), (5, 1, 4), (3, 2, 16)):
        p = 2**s-1
        length = k*p**e
        n = 1+length**2
        assert fmpz(n).is_prime() and p**e > k+4
        choices = hits = 0
        for seed in range(2, n-1):
            if pow(seed**3-seed, n//2, n) != 1:
                continue
            choices += 1
            if n < 20_000 or choices % 127 == 0:
                hits += independent(n, s, e, k, seed)
            else:
                hits += check(n, s, e, produce(n, k, seed))
        assert 2*choices == length**2-4
        assert 2*(choices-hits) == (length//p)**2-4
        print("Exact seed counts n, eligible, accepted, failed", n, choices, hits, choices-hits)


def trials():
    tests = primes = found = sources = negatives = 0
    for s in (3, 5, 7, 13):
        p = 2**s-1
        assert fmpz(p).is_prime()
        for e in range(1, 8):
            for k in range(20, 2001, 20):
                if k % p == 0 or p**e <= k+4:
                    continue
                n = 1+(k*p**e)**2
                prime = bool(fmpz(n).is_prime())
                seed = 9
                assert fmpz(seed**3-seed).jacobi(n) == 1
                tests += 1
                primes += prime
                if prime:
                    ok = independent(n, s, e, k, seed)
                    found += ok
                    while not ok:
                        seed += 1
                        if fmpz(seed**3-seed).jacobi(n) == 1:
                            sources += 1
                            ok = independent(n, s, e, k, seed)
                else:
                    for x in (seed, 2, 3):
                        assert not check(n, s, e, produce(n, k, x))
                        negatives += 1
    assert (tests, primes, found, sources, negatives) == (2198, 216, 216, 0, 5946)
    print("Reduced labels, primes, seed-nine successes, retries, rejects",
          tests, primes, found, sources, negatives)
    for e, k in ((1, 1300), (2, 740)):
        n = 1+(k*P**e)**2
        # Independent Pocklington check with the known factor P^(2e) of n-1.
        assert P**(4*e) > n and pow(2, n-1, n) == 1
        assert gcd(pow(2, (n-1)//P, n)-1, n) == 1
        assert independent(n, S, e, k, 9)
        print("M521 sample e, k, certified bits", e, k, n.bit_length())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    production()
    trials()
    exhaustive()
    print("CPU seconds", process_time()-start)
