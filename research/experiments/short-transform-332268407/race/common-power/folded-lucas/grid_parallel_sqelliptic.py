"""One 3-adic elliptic norm for a physical cell, plus finite precision checks."""
from math import comb, isqrt
from time import process_time

from flint import arb, ctx, fmpz, fmpz_poly, nmod_poly
from grid_parallel_sqbranch import exponent, logarithm, log81, phase81

X = nmod_poly([0, 1], 3)


def dickson(n):
    """D_n(x+x^-1) = x^n+x^-n."""
    lo, hi = X*0+2, X
    for bit in bin(n)[2:]:
        middle = lo*hi-X
        if bit == "0":
            lo, hi = lo*lo-2, middle
        else:
            lo, hi = middle, hi*hi-2
    return lo


def lifted_trace(e, h, quotient):
    """Identify elliptic trace digits from each irreducible torus orbit."""
    base = 3**h
    log = log81 if h == 4 else logarithm
    lookup = {log(t):t for t in range(1, base, 3)}
    assert len(lookup) == base//3
    digits = [X*0 for _ in range(h-1)]
    marks = X*0
    hits = 0
    for factor, multiplicity in quotient.factor()[1]:
        assert multiplicity == 1 and e % factor.degree() == 0
        # w=1/(x+2), so the product of (1-wT) over this orbit is
        # factor(T-2)/factor(-2), repeated according to the orbit length.
        reciprocal = factor.compose(X-2)
        coefficients = (reciprocal*int(reciprocal[0]))**(e//factor.degree())
        data = [int(coefficients[i]) for i in range(1, e+1)]
        if h == 4:
            value = phase81(data)
        else:
            value = exponent([(-1)**j*a % 3 for j,a in enumerate(data, 1)])
        other = quotient//factor
        gcd, multiplier, _ = other.xgcd(factor)
        assert gcd == 1
        projector = (other*multiplier) % quotient
        residue = lookup[value]
        if residue == base-2:
            marks += projector
            hits += factor.degree()
        v = (residue-1)//3
        for i in range(h-1):
            digit = (v+1)%3-1
            digits[i] += digit*projector
            v = (v-digit)//3
    # A digit which is 0, 1 or -1 at a root modulo 3 becomes that same
    # signed digit modulo 3^(k+1) after raising to 3^k.
    modulus = nmod_poly([int(c) for c in quotient.coeffs()], base)
    trace = nmod_poly([1], base)
    for i, digit in enumerate(digits, 1):
        lift = nmod_poly([int(c) for c in digit.coeffs()], base)
        trace += (3**i)*lift.pow_mod(3**(h-i-1), modulus)
    return fmpz_poly([int(c) for c in trace.coeffs()]), hits, marks


def valuation(n):
    assert n
    count = 0
    while n % 3 == 0:
        count += 1
        n //= 3
    return count, int(n%3)


def independent(e):
    total = 2*3**e
    entries = {}
    for t in range(1, isqrt(total)+1, 2):
        if not t%3:
            continue
        n = total-t*t
        # Count all reduced positive forms of discriminant -4n.
        count = 0
        for a in range(1, isqrt(4*n//3)+1):
            for half_b in range(a//2+1):
                c, remainder = divmod(n+half_b**2, a)
                if not remainder and a <= c:
                    count += 1 if half_b == 0 or 2*half_b == a or a == c else 2
        assert count % 2 == 0
        divisors = 1
        for _, power in fmpz(n).factor():
            divisors *= power+1
        entries[t] = count//2
        assert entries[t]%2 == (divisors//2)%2
    assert sum(entries.values()) == (3**e+1)//4
    return entries


def reduced(e, h):
    start = process_time()
    q = 3**e
    size = (q+1)//4
    quotient = dickson(size)
    assert quotient.degree() == size
    assert quotient.gcd(quotient.derivative()) == 1
    trace, hits, marks = lifted_trace(e, h, quotient)
    degree = marks.degree()
    circle = X**(2*size)+1
    support = marks.compose_mod(X-X**(2*size-1), circle)
    terms = sum(bool(c) for c in support.coeffs())
    assert degree >= max(hits, size-hits) and terms*hits >= size
    build = process_time()
    lifted = fmpz_poly([int(c) for c in quotient.coeffs()])
    square = (trace+2)**2 % lifted
    threshold = 3**(2*h-1)
    denominator = lifted.resultant(square-threshold)
    numerator = lifted.resultant(square-2*threshold)
    end = process_time()
    order, unit = valuation(denominator)
    order2, unit2 = valuation(numerator)
    assert order == order2 and order % 2 == hits%2 == (unit != unit2)
    counts = independent(e)
    checked = sum(n for t,n in counts.items() if (t*t-1) % (3**h) == 0)
    assert checked == hits
    print("e, h, degree, hits, valuation, indicator degree, Laurent terms, build, norm",
          e, h, size, hits, order, degree, terms, round(build-start, 6), round(end-build, 6))


def moment_precision(k, b):
    value = b*k
    while k >= 3:
        k //= 3
        value += k-1
    return value


def perturbation(e, h, k, offset):
    """Change the real multiplicities on a small analogue of the block."""
    table = independent(e)
    b = h-2
    coarse = 3
    binary = 4
    delta = {}
    for j in range(k+1):
        for shift, sign in ((0,1),(coarse,-1),(binary,-1),(coarse+binary,1)):
            t = 1+2*3**b*(offset+j+shift)
            delta[t] = delta.get(t, 0)+sign*(-1)**j*comb(k,j)
    assert all(t in table for t in delta)
    for modulus in (3**(h-1), 2*binary):
        for r in {t % modulus for t in delta}:
            assert not sum(v for t,v in delta.items() if t%modulus==r)
    alternate = {t:n+delta.get(t, 0) for t,n in table.items()}
    assert min(alternate.values()) >= 0
    assert sum(v for t,v in delta.items() if (t*t-1)%(3**h)==0) % 2
    precision = moment_precision(k, b)
    for degree in range(21):
        change = sum(v*pow(2*(3**e-t*t), degree) for t,v in delta.items())
        assert change % 3**precision == 0

    def characteristic(counts):
        variable = nmod_poly([0,1], 3**precision)
        result = variable*0+1
        for t, count in counts.items():
            result *= (variable-2*(3**e-t*t))**count
        return result

    assert characteristic(table) == characteristic(alternate)
    print("Perturbed e, h, k, offset, trits", e,h,k,offset,precision)


def full_bounds():
    e = 218_103_833
    h = 109_051_904
    width = 1 << 27
    degree = width+3**7+2**29
    step = 3**8
    second = (degree//step+1)*step
    assert second > degree and (1+2*(second+degree))**2 < 3**(e-2*(h-8))
    assert (1+900_000)**2 < 3**(e-2*h)
    assert isqrt(2*3**(e-2*h))+2 < 2**21
    offsets = [i+j+k for i in (0,width) for j in (0,3**7) for k in (0,2**29)]
    assert sum(i%step==0 for i in offsets) == 1
    bits = e*arb(3).log()/arb(2).log()
    assert 345_686_396 < bits < 345_686_397
    assert 350_000_000*arb(2).log()+2 < 2**28
    assert 2*350_000_000*arb(2).log()+2 < 2**29
    assert (bits+1)/2 < 172_843_199
    assert bits/2-126+19 > 172_843_090
    assert 172_843_199+85+21 == 172_843_305
    assert 345_686_394-172_843_305 == 172_843_089
    assert e.bit_length()+2+width < 172_843_072
    trits = moment_precision(width, h-8)
    print("Full-size raw and divided trace characteristic precisions",
          trits, trits-width)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    for e, h in ((3,3),(5,3),(7,4)):
        reduced(e,h)
    perturbation(9,3,4,0)
    full_bounds()
