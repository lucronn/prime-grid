"""Shared quadratic radical probes on the 1+58 S^2 interval."""

from math import gcd, isqrt, prod
from time import process_time

from flint import arb, ctx, fmpz

from proth_diffusion_fareypool import FIRST, SIZE, U
from proth_diffusion_fareysectionpair import PAIRS
from proth_diffusion_fareyshell import odds


M = 2*U+1
SURVIVORS = 13_894_426


def mul(x, y, c, modulus):
    """Product in the quadratic algebra with t^2=c."""
    a, b = x
    h, k = y
    return (a*h+c*b*k) % modulus, (a*k+b*h) % modulus


def local_sign(z, c, p):
    """Evaluate in both field components or directly in the quadratic field."""
    a, b = z
    if pow(c, (p-1)//2, p) == 1:
        t = int(fmpz(c % p).sqrtmod(p))
        return prod(int(fmpz(a+off*b).jacobi(p)) for off in (t, -t))
    y = (1, 0)
    for bit in bin((p*p-1)//2)[2:]:
        y = mul(y, y, c, p)
        if bit == "1":
            y = mul(y, z, c, p)
    assert y in ((0, 0), (1, 0), (p-1, 0))
    return -1 if y[0] == p-1 else y[0]


def bridge_count(n, factors):
    """Count roots by lifting, with independent primitive norm counts at small size."""
    counts = []
    for c in (29, -2):
        roots = prod(2 if pow(c, (p-1)//2, p) == 1 else 0 for p, _ in factors)
        if n < 100_000:
            assert roots == sum((x*x-c) % n == 0 for x in range(n))
        counts.append(roots)
    assert counts[0] == counts[1]
    if n < 100_000_000:
        points = 0
        for y in range(1, isqrt(n//2)+1):
            x2 = n-2*y*y
            x = isqrt(x2)
            if x*x == x2 and gcd(x, y) == 1:
                points += 1
                r = x*pow(y, -1, n) % n
                assert (r*r+2) % n == 0
        assert 2*points == counts[0]
    return counts[0]


def reduced():
    labels = primes = false_hits = checks = negative = collisions = 0
    missed = 0
    for u in range(3, 15):
        for i in range(32):
            s = 1+6*i
            if 29*s*s >= 2 << (2*u):
                break
            S = s << u
            n = 1+58*S*S
            w = 58*S
            factors = [(int(p), int(e)) for p, e in fmpz(n).factor()]
            roots = bridge_count(n, factors)
            prime = bool(fmpz(n).is_prime())
            assert (roots % 4 == 2) == prime == (pow(3, (n-1)//2, n) == n-1)
            labels += 1
            primes += prime
            false_hits += bool(roots and not prime)
            split_factor = any(p*p <= n and p % 8 in (1, 3) for p, _ in factors)
            missed += not prime and not split_factor
            for c in (29, -2):
                z, residual = (1, 0), 1
                support = set()
                for j in range(8):
                    sign = (-1)**j
                    sj = 1+6*j
                    h = 1+sign*(sj << u)*w
                    delta = s-sign*sj
                    short = delta*delta-c*s*s
                    assert (h*s-delta) % n == 0
                    assert gcd(n, short) == gcd(n, c+29*delta**2*(2 << (2*u)))
                    # Combine a translated seed, then double by Newton's rule.
                    z = mul(z, (h, 1), c, n)
                    residual = residual*short*pow(s, -2, n) % n
                    computed = prod(local_sign(z, c, p)**e for p, e in factors)
                    assert computed == fmpz(residual).jacobi(n)
                    negative += computed == -1
                    z = mul(z, z, c, n)
                    residual = residual**2 % n
                    assert (z[0]**2-c*z[1]**2) % n == residual
                    incoming = {p for p, _ in factors if short % p == 0}
                    support.update(incoming)
                    assert {p for p, _ in factors if residual % p == 0} == support
                    collisions += len(incoming)
                    checks += 1
    print("Labels, primes, composite root hits, products, negative signs and factor hits",
          labels, primes, false_hits, checks, negative, collisions)
    print("Composites missed by all split primes through sqrt(n)", missed)


def shared():
    """General rational-map residual evaluated directly and by homogenization."""
    checks = nonunits = nontrivial = 0
    for c in (29, -2):
        for d in range(1, 10):
            P = [(1+2*k, k-3) for k in range(d+1)]
            Q = [(d-k, k%3-1) for k in range(d+1)]

            def homogenize(coefficients):
                a = b = 0
                for k, (x, y) in enumerate(coefficients):
                    factor = (-1)**k*(-58)**((d-k)//2)
                    if (d-k) % 2:
                        x, y = -58*y, x
                    a += factor*x
                    b += factor*y
                return a, b

            a, b = homogenize(P)
            h, k = homogenize(Q)
            real = a*a-58*b*b-c*(h*h-58*k*k)
            imag = 2*(a*b-c*h*k)
            bound = real*real+58*imag*imag
            assert bound > 0
            for u in range(3, 10):
                for i in range(16):
                    S = (1+6*i) << u
                    n = 1+58*S*S
                    w = 58*S
                    x, y = [sum((r+t*w)*pow(S, j, n) for j, (r, t) in enumerate(poly))
                            for poly in (P, Q)]
                    diff = x*x-c*y*y
                    assert (diff*pow(w, 2*d, n)-real-imag*w) % n == 0
                    assert bound % gcd(diff, n) == 0
                    nontrivial += gcd(diff, n) > 1
                    nonunits += gcd(y, n) > 1
                    checks += 1
    print("Shared polynomial checks, nonunit denominators, residual gcd hits",
          checks, nonunits, nontrivial)


def target():
    top = FIRST+6*(SIZE-1)
    assert 29*top**2 < 2**63
    hits = 0
    for i, p in PAIRS:
        s = FIRST+6*i
        assert p < SIZE and fmpz(p).is_prime() and (1+58*s*s*pow(4, U, p)) % p == 0
        for c in (29, -2):
            assert (pow(c, (p-1)//2, p) == 1) == (p % 8 in (1, 3))
            if p % 8 not in (1, 3):
                continue
            root = int(fmpz(c % p).sqrtmod(p))
            for x in (root, -root):
                j = (i-s*x*pow(6, -1, p)) % p
                short = abs((6*(i-j))**2-c*s*s)
                g = gcd(short, 1+29*s*s*pow(2, M, short))
                assert g % p == 0
                hits += 1
    print("Known target pairs, radical hits over both signs and both radicands",
          len(PAIRS), hits)
    assert 29*FIRST**2 > 2**28
    loss = sum((2*((SIZE-1)//(1 << (b-1))+1)-1)*(1 << (b+1))
               for b in range(25, 30))
    bits = M+28
    total = bits*SURVIVORS-loss
    log58 = arb(58).log()/arb(2).log()
    single = (bits-10-4*128)/(2*log58)
    full = (total-10-4*128)/(2*log58+4*U)
    print("LCM loss cap, scaled degree floor, unscaled full degree floor, common size log2")
    print(loss, single.floor(), full.floor(), (total-10)//4)
    print("Conditional upper for 12 tests", (arb("14.394")*12*arb("2.2")/SURVIVORS).str(12))


def split_limit():
    """Grant every split-factor incidence up to the common square-root ceiling."""
    cutoff = 1 << 17
    prefix = arb(1)
    for p in range(2, cutoff):
        if fmpz(p).is_prime():
            x, y = characters(p)
            for sign in (1, x, y, x*y):
                prefix *= arb(p)/(p-sign)
    print("Biquadratic prefix", prefix.str(12))
    bits = 166_096_435
    log_limit = bits*arb(2).log()
    delta = 1/(4*log_limit+14)
    upper = arb(1).exp()*(1+1/delta)
    sample = 232*16
    for j in range(3):
        partial = peak = 0
        L = arb(0)
        for k in range(1, sample+1):
            a, b = characters(k)
            term = (a, b, a*b)[j]
            partial += term
            peak = max(peak, abs(partial))
            L += arb(term)/k
        assert partial == 0
        length = arb(sample).log()
        L += arb(peak)/sample+delta*length*(1+length)
        print("Character, max partial sum and upper L", j, peak, L.str(12))
        upper *= L
    gain = (arb(4)/cutoff).exp()*(upper/prefix).sqrt()
    assert gain < arb("7742.521")
    print("Split-only gain and conditional discovery bound",
          gain.str(12), (gain*12*arb("2.2")/SURVIVORS).str(12))
    return gain


def characters(k):
    return int(k % 8 in (1, 3))-int(k % 8 in (5, 7)), int(fmpz(k).jacobi(29))


def known_gains():
    """Lower-bound the gain already used by the complete sieve through 2^24."""
    sieve = odds(1 << 24)
    base = arb(0)
    split = arb(0)
    classes = []
    for r in range(116):
        x, y = characters(2*r+1)
        if x*y == 1:
            classes.append((r, x == 1))
    counts, extra_counts = [], []
    for b in range(17, 24):
        step = 1 << (b-4)
        count = extra = 0
        for a in range(1 << b, 2 << b, step):
            lo, hi = a//2, (a+step)//2
            for r, both in classes:
                hits = sieve[lo+(r-lo)%116:hi:116].count(1)
                count += hits
                base += arb(2*hits)/(a+step)
                if both:
                    extra += hits
                    split += arb(2*hits)/(a+step)
        counts.append(count)
        extra_counts.append(extra)
    assert counts == [5378, 10160, 19396, 36779, 70099, 134054, 256966]
    print("Known extra-split counts", extra_counts)
    print("Lower gains, new survival lower", base.exp().str(12), split.exp().str(12),
          (base.exp()*arb("1.02358e-7")).str(12))
    assert base.exp()*arb("1.02358e-7") > arb("1.78825")/SURVIVORS
    return base.exp(), split.exp()


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    reduced()
    shared()
    target()
    base, split = known_gains()
    split_gain = split_limit()/split
    short_gain = arb("14.394")/base
    for remaining in (short_gain, split_gain):
        print("Remaining gain and twelve-try success bound",
              remaining.str(12), (remaining*12*arb("2.2")/SURVIVORS).str(12))
    print("CPU seconds", process_time()-start)
