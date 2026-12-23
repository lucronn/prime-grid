"""Enforce quarter-order labels with private congruences and one Bernoulli read."""
from hashlib import sha256
from itertools import product
from math import expm1, gcd, log, log1p, prod
from random import Random
from time import process_time

from flint import arb, ctx, fmpq, fmpz, nmod_poly

from grid_circle_certified import verify
from grid_reuse_subset import LIMIT, quarter_ok
from grid_reuse_subset_audit import products
from grid_strip_holdout import small_primes
from proth_divisor_order import Q


M = 332_099_460
BITS = 1245
COUNT = 25
CUTOFF = 601
K = Q**3


def wheel():
    """Each special prime enforces one forbidden exponent of one factor."""
    standard = set(small_primes(CUTOFF))
    zeros = [p for p in small_primes(117361) if p > 13 and pow(2, M, p) == p-1]
    assert len(zeros) == COUNT
    assert all(p in zeros or pow(2, M, p) != p-1 for p in standard if p > 2)
    free = sorted(standard-set(zeros))
    roots = {p: -pow(2, -M, p) % p for p in free if p > 13}
    twos = [p for p, r in roots.items() if p % 4 == 1 and r != 1][:COUNT]
    ones = [p for p, r in roots.items() if p not in twos and r**2 % p != 1
            and r**3 % p != 1][:COUNT]
    assert len(twos) == len(ones) == COUNT
    owned = []
    for p, q, r in zip(zeros, ones, twos, strict=True):
        root = int(fmpz(roots[r]).sqrtmod(r))
        constraints = {p: 2, q: roots[q], r: root}
        for exponent, (mod, residue) in enumerate(constraints.items()):
            zero = [j for j in range(5) if (1+pow(2, M, mod)*pow(residue, j, mod)) % mod == 0]
            assert zero == [exponent], (mod, exponent, zero)
        owned.append(constraints)
    return sorted(standard.union(zeros)), owned


def build():
    primes, owned = wheel()
    stride = prod(primes)*K
    assert stride.bit_length() == 1196
    assert Q not in primes and fmpz(Q).is_prime()
    factors = []
    trials = 0
    for i, constraints in enumerate(owned):
        target = pow(1+Q, 1 << i, K)
        residue = 1
        for mod, value in {**constraints, K: target}.items():
            other = stride//mod
            residue += (value-1)*other*pow(other, -1, mod)
        lo = 1 << BITS
        candidate = fmpz(lo+(residue-lo) % stride)
        while not candidate.is_probable_prime():
            candidate += stride
            trials += 1
        p = int(candidate)
        assert lo <= p < lo+(1 << (BITS-20))
        assert all(p % r == constraints.get(r, 1) for r in primes)
        assert p % K == target
        # The known part of p−1 is already larger than sqrt(p).
        known = [r for r in primes if r > 211 and r not in constraints]
        assert prod(known)**2 > p
        assert any(verify(p, known, base) for base in range(2, 12))
        factors.append(p)
    assert len(set(factors)) == COUNT
    data = b"".join(p.to_bytes(156, "big") for p in factors)
    assert sha256(data).hexdigest() == "4479b4e133f960c6dac0048a933c960dec62ee1a692a3cfd889f2d9eeb1f038e"
    print("Factors, wheel size, failed trials, SHA-256", len(factors), len(primes),
          trials, sha256(data).hexdigest())
    return factors, primes


def decode(rounded, q, width):
    """Read the count, and if at most two, recover the original masks."""
    assert 2*((1 << width)-1) < q
    residue = int(rounded)*pow(-3, -1, q**3) % q**3
    count = residue % q
    assert count < 1 << width
    if count > 2:
        return count, None
    first = residue//q % q
    second = (2*(residue//(q*q))+first) % q
    if count == 2:
        root = int(fmpz((2*second-first*first) % q).sqrtmod(q))
        assert root != 0
        tags = [(first+sign*root)*pow(2, -1, q) % q for sign in (1, -1)]
    else:
        tags = [first] if count else []
    assert sum(pow(1+q, t, q**3) for t in tags) % q**3 == residue
    assert all(0 <= t < (1 << width)-1 for t in tags)
    return count, sorted((1 << width)-1-t for t in tags)


def power_sum(rounded, degree, q):
    """Normalize one new base-q digit from a read at the same index."""
    digit, rem = divmod(int(rounded), q**degree)
    assert not rem
    return digit*pow((-1)**(degree+1)*3, -1, q) % q


def locations(moments, q, width):
    """Newton identities for the monic polynomial with complement-mask roots."""
    coeffs = [1]
    for k in range(1, len(moments)+1):
        total = sum(a*v for a, v in zip(reversed(coeffs), moments[:k], strict=True))
        coeffs.append(-total*pow(k, -1, q) % q)
    roots = nmod_poly(coeffs[::-1], q).roots()
    assert len(roots) == len(moments)
    return sorted((1 << width)-1-int(t) for t, _ in roots)


def exact():
    """Compute the full Bernoulli number, then independently test each label."""
    cases = labels = hits = extra = 0
    multiplicities = set()
    for m in (6, 8, 10):
        for w in (1, 7, 13, 19, 31, 37, 43, 49, 61, 67, 73, 91, 109, 133, 247):
            s = w << m
            if s > 20000:
                continue
            b = s % 125
            divisors = [d for d in range(1, w+1) if w % d == 0]
            primes = [p for d in divisors if fmpz(p := 1+(d << m)).is_prime()]
            correction = sum((fmpq(3*(s//(p-1)+b), p) for p in primes), fmpq(0))
            if 2*correction >= 1:
                continue
            weight = 3*(1-fmpz(3)**(s//2))//2
            kernel = weight*fmpq.bernoulli(s)
            signal = (s-b)*kernel
            rounded = (signal+fmpq(1, 2)).floor()
            assert signal-rounded == correction
            assert signal.q == prod(primes)
            assert (rounded+3*sum(s//(p-1) for p in primes)) % 125 == 0
            for degree in range(1, 5):
                shift = s % 5**(degree+1)
                if s == shift:
                    continue
                entries = [(p, s//(p-1)) for p in primes]
                tail = sum((fmpq(3*(a+shift)*(1-a)**degree, p)
                            for p, a in entries), fmpq(0))
                if 2*abs(tail) >= 1:
                    continue
                extended = (s-shift)*(1+s)**degree*kernel
                value = (extended+fmpq(1, 2)).floor()
                assert extended-value == tail
                assert (value+3*sum(a*(1-a)**degree for p, a in entries)) % 5**(degree+1) == 0
                extra += 1
            cases += 1
            labels += len(divisors)
            hits += len(primes)
            multiplicities.add(len(primes))
    assert multiplicities == {0, 1, 2, 3} and (cases, labels, hits) == (19, 40, 16)
    print("Exact Bernoulli cases, labels, hits, additional windows", cases, labels, hits, extra)


def reduced():
    """Form exact principal parts for three full quarter-order toy grids."""
    m = 12
    q = 7
    k = q**3
    for expected, other in enumerate((30854321191, 4383512611171, 157299270956521)):
        factors = (1654086154267, other)
        for i, (f, private) in enumerate(zip(factors, ((17, 11, 5), (241, 19, 13)), strict=True)):
            assert fmpz(f).is_prime() and f % k == pow(1+q, 1 << i, k)
            for j, p in enumerate(private):
                assert factors[1-i] % p == 1
                assert [e for e in range(5) if (1+(f**e << m)) % p == 0] == [j]
        r = prod(factors)
        s = r**4 << m
        b = s % k
        poles = [2]
        for u, v, e in product(range(5), range(5), range(1, m+1)):
            p = 1+((factors[0]**u*factors[1]**v) << e)
            if fmpz(p).is_prime():
                poles.append(p)
        denominator = prod(poles)
        # von Staudt gives the numerator modulo the denominator. The
        # multiplier contains k, so this suffices for real rounding modulo k.
        numerator = -sum(denominator//p for p in poles) % denominator
        modulus = k*denominator
        weight = (s-b)*3*(1-pow(3, s//2, 2*modulus))//2
        value = fmpq(weight*numerator % modulus, denominator)
        rounded = (value+fmpq(1, 2)).floor()
        direct = [j for j, v in enumerate((1, *factors, r))
                  if fmpz(1+(r**3*v << m)).is_prime()]
        assert len(direct) == expected
        assert decode(rounded, q, 2) == (expected, direct)
        moments = []
        for degree in range(1, 5):
            span = q**(degree+1)
            modulus = span*denominator
            scale = 3*(1-pow(3, s//2, 2*modulus))//2
            y = (s-s%span)*(s+1)**degree
            z = fmpq(scale*y*numerator % modulus, denominator)
            digit = power_sum((z+fmpq(1, 2)).floor(), degree, q)
            assert digit == sum((3-j)**degree for j in direct) % q
            moments.append(digit)
        if direct:
            assert locations(moments[:expected], q, 2) == direct
        print("Full toy, denominator primes, mod 343, masks", len(poles), int(rounded) % k, direct)


def screen(factors):
    """Each row is a bit set of the 4,096 possible low masks."""
    r = prod(factors)
    cols = 1 << 12
    live = [(1 << cols)-1]*(1 << (COUNT-12))
    live[0] -= 1
    powers = [1 << j for j in range(cols)]
    primes = list(small_primes(LIMIT))
    expected_counts = {CUTOFF: 33554431, 4093: 25971715, LIMIT: 22300222}
    for p in primes[1:]:
        base = -pow(2, M, p)*pow(r, 3, p) % p
        left = products(factors[:12], p, base)
        right = products([pow(f, -1, p) for f in factors[12:]], p, 1)
        blocked = [0]*p
        for x, mask in zip(left, powers, strict=True):
            blocked[x] |= mask
        for j, x in enumerate(right):
            if blocked[x]:
                live[j] &= ~blocked[x]
        if p in expected_counts:
            survivors = sum(row.bit_count() for row in live)
            assert survivors == expected_counts[p]
            print("Sieve cutoff, survivors", p, survivors)
    digest = sha256(b"".join(row.to_bytes(cols//8, "little") for row in live))
    assert digest.hexdigest() == "3e898d01492dbba006d1c93f9782e03c6dd0ed5ea13b1524983e718f86cfe5b2"
    print("Packed bit digest", digest.hexdigest())
    primorial = prod(primes)
    head = pow(2, M, primorial)*pow(r, 3, primorial) % primorial
    rng = Random(2026121822)
    for mask in rng.sample(range(1, 1 << COUNT), 512):
        v = prod(f for i, f in enumerate(factors) if mask >> i & 1)
        expected = gcd(1+head*v, primorial) == 1
        row, col = divmod(mask, cols)
        assert (live[row] >> col) & 1 == expected
    rate = prod(p/(p-1) for p in primes)/((M+4*r.bit_length())*log(2))
    print("Model after sieve, mean and chance", survivors*rate, -expm1(survivors*log1p(-rate)))


def production(factors, primes):
    r = prod(factors)
    assert r.bit_length() == COUNT*BITS+1
    assert M % 60 == 0 and 4*r.bit_length() < M
    assert quarter_ok(factors, M//4+1) > 0
    assert (M+1)*5**COUNT*(M+4*r.bit_length()) < 2**115
    assert 6*(1 << COUNT)*(r+K) < 1 << (3*(r.bit_length()-1))
    assert r**4 < 1 << (4*COUNT*BITS+1)
    assert (1 << COUNT)*(M+4*r.bit_length()) < 2**54
    assert 4+COUNT+10001*Q.bit_length()+10000*r.bit_length() < M
    lower = int(((M+3*COUNT*BITS+BITS)*arb(2).log()/arb(10).log()).floor().unique_fmpz())+1
    upper = int(((M+4*COUNT*BITS+1)*arb(2).log()/arb(10).log()).floor().unique_fmpz())+1
    assert lower > 100000000 and 1+4*(r.bit_length()-1) < M
    b = pow(2, M, K)*pow(r, 4, K) % K
    assert gcd(b+1, Q) == 1 and K.bit_length() == 82
    print("R bits, candidate digit bounds, S mod K", r.bit_length(), lower, upper, b)
    print("Unwanted assignments blocked", 5**COUNT-2**COUNT)
    baseline = prod(p/(p-1) for p in primes if p <= CUTOFF)
    mean = ((1 << COUNT)-1)*baseline/((M+4*r.bit_length())*log(2))
    print("Screen factor, modeled mean and Poisson chance", baseline, mean, -expm1(-mean))
    rng = Random(2026121821)
    for i in range(80):
        masks = sorted(rng.sample(range(1, 1 << COUNT), i % 8))
        # Construct the actual rational correction on planted hit labels.
        y = 0
        for j in masks:
            v = prod(p for bit, p in enumerate(factors) if j >> bit & 1)
            a = r//v
            p = (pow(2, M, K)*r**3*v+1) % K
            y -= 3*(a+b)*pow(p, -1, K)
        count, labels = decode(y % K, Q, COUNT)
        assert count == len(masks)
        assert labels == (masks if len(masks) <= 2 else None)
        moments = []
        for degree in range(1, count+1):
            span = Q**(degree+1)
            shift = pow(2, M, span)*pow(r, 4, span) % span
            correction = 0
            for j in masks:
                a = prod(p for bit, p in enumerate(factors) if not j >> bit & 1)
                n = (1+shift*pow(a, -1, span)) % span
                correction += 3*(a+shift)*pow(1-a, degree, span)*pow(n, -1, span)
            moments.append(power_sum(-correction % span, degree, Q))
        if masks:
            assert locations(moments, Q, COUNT) == masks
        # A zero bit can be imposed by dividing the index S by its factor.
        excluded = 0
        for bit in range(COUNT):
            if len(masks) <= 2:
                break
            selected = [j for j in masks if not j >> bit & 1]
            if selected:
                masks = selected
                excluded |= 1 << bit
        assert len(masks) <= 2
        removed = prod(p for bit, p in enumerate(factors) if excluded >> bit & 1)
        signals = []
        for j in masks:
            v = prod(p for bit, p in enumerate(factors) if j >> bit & 1)
            signals.append(r//(v*removed))
        _, predicted = decode(-3*sum(signals), Q, COUNT)
        assert [j ^ excluded for j in predicted] == masks
    print("Production planted count and location checks", 80)
    screen(factors)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    started = process_time()
    exact()
    reduced()
    production(*build())
    print("CPU seconds", process_time()-started)
