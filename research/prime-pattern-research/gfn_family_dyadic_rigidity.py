"""Exact bounds for the universal divisor progression, without testing any target."""

from fractions import Fraction
from functools import cache
from math import comb, factorial, isqrt, prod

from gfn_family_eighth_stock import HIGH, LOW, U, integer_root


DEGREES = (2, 4, 8, 16)
COLUMNS = 2675


def trial_primes(limit):
    live = bytearray([1]) * (limit+1)
    for p in range(2, isqrt(limit)+1):
        if live[p]:
            live[p*p::p] = bytes(len(range(p*p, limit+1, p)))
    return [n for n in range(2, limit+1) if live[n]]


def certify(p):
    """A Proth witness forces a divisor larger than sqrt(p) at every prime factor."""
    step = (p-1) & (1-p)
    assert step * step > p
    for base in range(2, 257):
        if pow(base, (p-1)//2, p) == p-1:
            return base
    raise ValueError(f"No certificate found for {p}")


def sieve_indices(degree, divisors):
    step = (1 << 25)//degree
    live = bytearray([1])*4096
    for q in divisors[1:]:
        if q*q > 1+step*4095:
            break
        first = (-pow(step, -1, q)) % q
        for i in range(first, len(live), q):
            live[i] = 0
    limit = ((step//2-2*degree)**2-1)//(degree-1)**2
    return [1+step*s for s in range(1, len(live))
            if live[s] and 1+step*s <= limit and (step*s) % (1 << 25)]


@cache
def auxiliary(degree, divisors):
    target = (1 << 24)//degree
    step = 2*target
    assert divisors[-1] > isqrt(1+step*4095)
    primes = []
    for s in range(1, 4096):
        p = 1+step*s
        if s % degree == 0 or (degree-1)**2*p >= (target-2*degree)**2:
            continue
        for q in divisors:
            if q*q > p:
                break
            if p % q == 0:
                break
        if q*q <= p:
            assert 1 < q < p and p % q == 0
            continue
        assert p % (1 << 25) != 1
        assert (p-1)//target == 2*s
        primes.append(p)
    assert primes and len(primes) == len(set(primes))
    assert primes == sieve_indices(degree, divisors)
    return primes, max(map(certify, primes))


def multiply(a, b, degree):
    product = [0]*(degree+1)
    for i, x in enumerate(a):
        for j, y in enumerate(b[:degree+1-i]):
            product[i+j] += x*y
    return product


def formal_root(f, t):
    """Generalized binomial expansion, truncated after the degree of f."""
    degree = len(f)-1
    assert f[0] == 1
    term = [1]+[0]*degree
    out = term.copy()
    scale = Fraction(1)
    for k in range(1, degree+1):
        term = multiply(term, [0]+f[1:], degree)
        scale *= (Fraction(1, t)+1-k)/k
        out = [x+scale*y for x, y in zip(out, term, strict=True)]
    return out


def check_root(d, t, p):
    r = d//t
    h = [1]+[(-1)**i*(i+2) for i in range(1, r+1)]
    f = [1]
    for _ in range(t):
        f = multiply(f, h, d)
    assert formal_root(f, t) == h+[0]*(d-r)
    clearing = t**d*factorial(d)
    for j in range(r+1, d+1):
        changed = f.copy()
        changed[j] += 1
        series = formal_root(changed, t)
        assert series[j] == Fraction(1, t)
        assert all(clearing % v.denominator == 0 for v in series)
        assert int(clearing*series[j]) % p != 0
    return d-r


def check_induction(d, t):
    e = t//2
    degree = d//e
    r = degree//2
    h = [1]+list(range(2, r+2))
    for j in range(r+1, degree+1):
        root = multiply(h, h, degree)
        root[j] += 1
        f = [1]
        for _ in range(e):
            f = multiply(f, root, d)
        assert formal_root(f, t)[j] == Fraction(1, 2)
    return degree-r


def audit(d, t, height, primes, witness, label):
    # The denominator bound tracks the farther of the two endpoints.
    factor = sum(Fraction(2*d*factorial(d), factorial(i)*factorial(d-i)) for i in range(d+1))
    assert factor == 2**(d+1)*d
    bound = int(factor)*height
    # Independent integer majorant by composition of the binomial polynomial.
    terms = [comb(d, i) for i in range(d+1)]
    majorant = [1]
    for j in range(1, d+1):
        majorant.append(sum(terms[i]*majorant[j-i] for i in range(1, j+1)))
        assert majorant[j] <= (2*d)**j
    complete = t**d*factorial(d)*(2*d*bound)**d
    degree = d//(t//2)
    maximum = t**d*factorial(d)*(2*d*bound)**degree
    modulus = prod(primes)
    print(label, d, t, len(primes), witness, modulus.bit_length(), complete.bit_length(),
          maximum.bit_length(), (modulus//maximum).bit_length()-1,
          (modulus//(bound*maximum)).bit_length()-1)
    assert (modulus > complete) == ((d, t) != (16, 16))
    assert modulus > maximum*bound
    return check_root(d, t, primes[0]), check_induction(d, t)


def count_pool():
    # Use the square-radix form v^(2^23)+1, with v=u^2 or 2u^2.
    assert 1_000_000**8 > HIGH
    pool = set()
    for scale in (1, 2):
        stride = 2 if scale == 1 else 1
        values = {scale*u*u for u in range(stride, 1_000_001, stride)
                  if LOW <= (scale*u*u)**4 <= HIGH}
        assert all(v % 2 == 0 for v in values)
        assert values.isdisjoint(pool)
        pool.update(values)
        print("Scale, size, smallest and largest v", scale, len(values), min(values), max(values))
    assert len(pool) == 46_399
    for d in DEGREES:
        assert (d//2)*((1 << 24)//d) == 1 << 23
        print("Degree and grid ceiling", d, len(pool)+d*COLUMNS)
    return len(pool)


def main():
    divisors = tuple(trial_primes(300_000))
    damage = induction = 0
    print("Route, d, t, primes, max witness, product, full, inductive, spare, trimmed (bits)")
    for d in DEGREES:
        height = integer_root(HIGH**d, 8)
        for k in range(d.bit_length()-1):
            e = 1 << k
            primes, witness = auxiliary(d//e, divisors)
            checks, lifted = audit(d, 2*e, height, primes, witness, "direct")
            damage += checks
            induction += lifted
            if d == 8 and e == 4:
                checks, lifted = audit(4, 2, U, primes, witness, "substitution")
                damage += checks
                induction += lifted
    print("Perturbations rejected, original and inductive", damage, induction)
    count_pool()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the integer checks")
    main()
