"""Encode up to three prime positions in a small residue of an exact gcd."""

from itertools import combinations
from math import gcd, lcm, prod
from random import Random
from time import process_time

from flint import arb, ctx, fmpz, nmod_poly
from gmpy2 import gcd as big_gcd
from gmpy2 import powmod

from grid_heritage_variants import D, LOWER, P, signed_weights

COUNT_MOD = 3**15


def layout(w, degree, bits, q, scale):
    """Return the common multiplier and a pair of choices at each bit."""
    assert fmpz(q).is_prime() and q % 8 == 3 and q > 2 << bits
    assert w % q and degree >= 4 and not degree & (degree-1)
    order = q*(q-1)//2
    target = (q-2)*pow(w, -degree, q*q) % (q*q)
    qroot = pow(target, pow(2*degree, -1, order), q*q)
    unit = (1 if w % 3 == 1 else -1)*pow(w, -1, COUNT_MOD)
    root = pow(unit, (COUNT_MOD//3+1)//2, COUNT_MOD)
    root += COUNT_MOD if root % 2 == 0 else 0
    stride = 2*COUNT_MOD
    root += stride*((qroot-root)*pow(stride, -1, q*q) % (q*q))
    assert root < stride*q*q
    t0 = scale*stride*q*q + root
    assert pow(w*t0*t0, degree, q*q) == q-2
    assert pow(w*t0*t0, degree, COUNT_MOD) == 1
    period = stride*q**7
    arms = []
    for j in range(bits):
        x = q*q << j
        extra = 6*x + 18*x*x + 36*x**3
        diff = stride*(extra*pow(stride, -1, q**7) % q**7)
        arms.append((scale*period + 1, scale*period + 1 + diff))
    assert all(1 <= a <= b and a % stride == b % stride == 1 for a, b in arms)
    return t0, arms


def multiplier(t0, arms, i):
    return t0*prod(pair[(i >> j) & 1] for j, pair in enumerate(arms))


def combined(t0, arms):
    return t0*prod(lcm(a, b) for a, b in arms)


def read_count(square, q):
    assert square % q == 1
    return ((1-square)//q * pow(2, -1, q)) % q


def count_only(residue):
    """Read parity and 14 ternary count digits from the product of labels."""
    count = int(residue % 3 == 2)
    step = 2
    for j in range(2, 16):
        modulus = 3**j
        count = next(c for c in (count, count+step, count+2*step)
                     if pow(2, c, modulus) == residue % modulus)
        step *= 3
    return count


def decode(square, q, degree, constant):
    """Input is G squared modulo q^7. Read the count and up to three indices."""
    count = read_count(square, q)
    if count == 0 or count > 3:
        return count, []
    mod = q**7
    u = (square*pow(1+constant, -2*count, mod)-1) % mod
    assert u % (q*q) == 0
    log = (6*u - 3*u*u + 2*u**3)*pow(12, -1, mod) % mod
    a = constant*pow(1+constant, -1, mod) % mod
    step = 12*degree*q*q
    terms = (a*step, a*(1-a)*step**2//2, a*(1-a)*(1-2*a)*step**3//6)
    moments = []
    for j, term in enumerate(terms[:count], 1):
        factor = q**(2*j)
        width = q*q if j < 3 else q
        assert log % factor == 0
        value = log//factor * pow(term//factor, -1, width) % width
        moments.append(value)
        log = (log-term*value) % mod
    # Newton's identities on the first three moments.
    coeff = [1]
    for j in range(1, count+1):
        dot = sum(coeff[j-i]*moments[i-1] for i in range(1, j+1))
        coeff.append(-dot*pow(j, -1, q) % q)
    roots = nmod_poly(coeff[::-1], q).roots()
    assert len(roots) == count
    return count, sorted(int(r) for r, _ in roots)


def reduced():
    degree, bits, q = 4, 2, 11
    for h in (351, 352):
        w = 31 << h
        t0, arms = layout(w, degree, bits, q, 1)
        bases = [w*multiplier(t0, arms, i)**2 for i in range(1 << bits)]
        assert max(bases) < 1 << (2*h)
        labels = [1 + b**degree for b in bases]
        exponent = (w*combined(t0, arms)**2)**degree//2
        modulus = lcm(*labels)
        actual = big_gcd(modulus, powmod(3, exponent, modulus)+1)
        hits = [i for i, n in enumerate(labels) if pow(3, (n-1)//2, n) == n-1]
        assert hits == [i for i, n in enumerate(labels) if fmpz(n).is_probable_prime()]
        assert bool(hits) == (h == 352)
        assert actual == prod(labels[i] for i in hits)
        assert count_only(int(actual % COUNT_MOD)) == len(hits)
        before_gcd = gcd(modulus % COUNT_MOD, (pow(3, exponent, COUNT_MOD)+1) % COUNT_MOD)
        assert before_gcd == 1 and int(actual % COUNT_MOD) == 1 + len(hits)
        constant = pow(w*t0**2, degree, q**7)
        assert decode(int(actual**2 % q**7), q, degree, constant) == (len(hits), hits)
        for size in range(4):
            for subset in combinations(range(1 << bits), size):
                value = prod(labels[i] for i in subset)**2 % q**7
                assert decode(value, q, degree, constant) == (size, list(subset))
        print("Reduced shift, label bits, prime indices, exponent bits, modulus bits",
              h, [n.bit_length() for n in labels], hits, exponent.bit_length(),
              modulus.bit_length())


def replay():
    ctx.prec = 160
    ctx.threads = 1
    start = process_time()
    k = signed_weights()[0][0]
    bits, q, scale = 23, 16_777_259, 64
    lower = scale*2*COUNT_MOD*q*q * (scale*2*COUNT_MOD*q**7)**bits
    h = LOWER + 1 - (P*k*lower*lower).bit_length()
    w = P*k << h
    t0, arms = layout(w, D, bits, q, scale)
    smallest = w*multiplier(t0, arms, 0)**2
    largest = w*multiplier(t0, arms, (1 << bits)-1)**2
    assert 1 << LOWER <= smallest <= largest < 1 << (2*h)
    assert gcd(t0, 6) == 1 and w % 3 and w % 2 == 0
    upper = w*combined(t0, arms)**2
    print("Parameters h, t0, count and three-hit bit lengths",
          h, t0, COUNT_MOD.bit_length(), (q**7).bit_length())
    print("Decimal log bounds", *[(D*arb(b).log()/arb(10).log()).str(14)
                                   for b in (smallest, largest)])
    print("Common exponent bits", int((D*arb(upper).log()/arb(2).log()).floor().unique_fmpz()))
    const = pow(w*t0*t0, D, q**7)
    rng = Random(2310)
    for count in [0, 1, 2, (1 << bits)-1, 1 << bits] + rng.sample(range(1 << bits), 256):
        assert count_only(pow(2, count, COUNT_MOD)) == count
    tested = 0
    for size in (0, 1, 2, 3, 4, 31):
        for _ in range(64):
            indices = sorted(rng.sample(range(1 << bits), size))
            square = 1
            residue = 1
            for i in indices:
                t = multiplier(t0, arms, i)
                label = 1 + pow(w*t*t, D, q**7)
                square = square*label**2 % q**7
                residue = residue*(1+pow(w*t*t, D, COUNT_MOD)) % COUNT_MOD
            assert count_only(residue) == size
            count, result = decode(square, q, D, const)
            assert count == size and result == (indices if size <= 3 else [])
            tested += 1
    print("Synthetic subsets", tested)
    for b in (smallest, largest):
        p = arb.const_euler().exp()*arb(1 << 28).log()/(D*arb(b).log())
        mass = (1-p)**(1 << bits)
        prob = arb(0)
        for i in range(1, 4):
            mass = mass*((1 << bits)+1-i)*p/(i*(1-p))
            prob += mass
        print("Model 1 to 3 hits", prob.str(12))
    reduced()
    print("Total CPU seconds", round(process_time()-start, 6))


if __name__ == "__main__":
    replay()
