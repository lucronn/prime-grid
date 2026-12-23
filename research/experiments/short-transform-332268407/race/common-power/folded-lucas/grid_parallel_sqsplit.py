"""Explicit all-split norm and finite density bounds for simultaneous roots."""
from math import gcd, prod
from random import Random
from time import process_time

from flint import arb, ctx, fmpz, fmpz_poly

from grid_strip_holdout import small_primes

BOUND = 4_000_000
RADICANDS = (-1, 6, 5, 7, 11, 13)
X = fmpz_poly([0, 1])


def polynomial(radicands):
    """Minimal polynomial of the sum of the selected square roots."""
    poly = X
    for d in radicands:
        a, b = fmpz_poly(), fmpz_poly()
        for c in reversed(poly.coeffs()):
            a, b = X*a+d*b+c, X*b+a
        poly = a*a-d*b*b
    assert poly.degree() == 1 << len(radicands)
    return poly


def full_degree(wheel):
    poly = polynomial(RADICANDS)
    disc = abs(poly.resultant(poly.derivative()))
    assert disc.bit_length() == 10208
    remainder = disc
    for q in small_primes(1000):
        while remainder%q == 0:
            remainder //= q
    while (factor := remainder.gcd(wheel)) > 1:
        remainder //= factor
    exceptions = (5_011_561, 111_229_561)
    assert remainder == exceptions[0]**4*exceptions[1]**2
    for q in exceptions:
        assert fmpz(q).is_prime()
        assert all(fmpz(d).jacobi(q) == 1 for d in RADICANDS)
    scale = wheel*prod(exceptions)
    assert scale.bit_length() == 5_766_968
    assert sum(arb(d).sqrt() for d in RADICANDS[1:]) < 15
    ratio = arb(2).log()/arb(10).log()
    low = 64*(scale.bit_length()-1+4)*ratio
    high = 64*(scale.bit_length()+33)*ratio
    assert 111106000 < low < high < 111106579
    print("Discriminant bits, exceptional primes, lower and upper decimal logs",
          disc.bit_length(), exceptions, float(low), float(high))
    # Every good linear root is simple. Check the predicted count directly.
    checks = positive = 0
    for q in [p for p in small_primes(1000) if p > 13] + [1901, 2909]:
        if disc%q:
            assert fmpz(q).is_prime()
            roots = sum(poly(i)%q == 0 for i in range(q))
            assert roots == 64*int(all(fmpz(d).jacobi(q) == 1 for d in RADICANDS))
            checks += 1
            positive += roots > 0
    assert (checks, positive) == (146, 3)
    print("Root counts from direct evaluations, with roots", checks, positive)
    return exceptions


def character_code(n, basis):
    return sum((fmpz(d).jacobi(n) == -1) << i for i, d in enumerate(basis))


def residue_constants(extra, primes, exceptions):
    modulus = 24*prod(extra)
    basis = (-1, 2, 3)+extra
    degree = 1 << (len(basis)-1)
    codes = [None]*modulus
    sums = [arb(0) for _ in range(2*degree)]
    frequencies = [0]*len(sums)
    for n in range(1, modulus, 2):
        if gcd(n, modulus) == 1:
            code = character_code(n, basis)
            codes[n] = code
            frequencies[code] += 1
            sums[code] -= (arb(n)/modulus).digamma()/modulus
    phi = sum(frequencies)
    assert min(frequencies) == max(frequencies) > 0
    # Walsh transform gives L(1,chi) for every nonprincipal product character.
    step = 1
    while step < len(sums):
        for i in range(len(sums)):
            if not i & step:
                sums[i], sums[i+step] = sums[i]+sums[i+step], sums[i]-sums[i+step]
        step *= 2
    assert all(x > 0 for x in sums[1:])

    rough, nonsplit = arb(1), arb(1)
    adjustment = [arb(1) for _ in sums]
    for q in primes:
        rough *= arb(q-1)/q
        code = codes[q%modulus]
        if code is not None:
            nonsplit *= arb(q*q-1)/(q*q)
            adjustment[code] *= arb(q-1)/(q+1)
    tail = arb(phi)*(1/arb(BOUND)**2+1/(arb(modulus)*BOUND))
    lower_ratios = []
    upper_ratios = []
    physical_constants = []
    for v in range(6, 2*degree, 8):
        middle = prod(val for i, val in enumerate(sums)
                      if i and (i & v).bit_count()%2 == 0)
        rho = middle*phi/modulus
        finite = rho*(nonsplit*adjustment[0]*adjustment[v])**(degree//2)
        lower = finite*(-degree*tail).exp()
        assert lower > arb("0.0368")
        physical_constants.append(lower)
        lower_ratios.append(rough/finite*(1-arb(2)**-20))
        upper_ratios.append(rough/lower*(1+arb(2)**-20))
        if degree == 64 and v == 6:
            exceptional = prod(1+arb(degree)/(q-1) for q in exceptions)
            norm_low = rough/finite*exceptional*(1-(degree-1)*tail)
            norm_high = rough/lower*exceptional
            assert arb("1.0022438") < norm_low < norm_high < arb("1.0022502")
            print("Degree-64 local multiplier bounds", float(norm_low), float(norm_high))

    if degree == 16:
        bits = 3_322_000
        assert min(lower_ratios) > arb("1.000411")
        assert max(upper_ratios) < arb("1.000668")
        cap = arb("2.402e-7")
    else:
        bits = 1_000_100
        assert min(lower_ratios) > arb("1.001109")
        assert max(upper_ratios) < arb("1.002286")
        cap = arb("2.372e-7")
    size = 100_000_000*arb(10).log()
    assert 4*degree*arb(BOUND).sqrt().sqrt()+degree**2/arb(BOUND).sqrt() < 17000*arb(2).log()
    assert 17_000+9*degree+2+32*(degree+1) < 20_000
    assert 20_000+(degree//4+1+degree+2)*bits+18_000 < size/(4*arb(2).log())
    log_gap = size-2*bits*arb(2).log()
    bound = 2/(min(physical_constants)*log_gap*(1-arb(2)**-21))
    assert bound < cap
    trials = 2_885_709 if degree == 16 else 2_922_206
    assert (1-cap)**(trials-1) > arb(1)/2
    print("Degree, modulus, phi, rough density, relative bounds, absolute cap",
          degree, modulus, phi, float(rough), float(min(lower_ratios)),
          float(max(upper_ratios)), float(bound))
    return codes


def observed(codes):
    """Count distinct labels and their root tuples in the same integer interval."""
    low = 1 << 28
    modulus = len(codes)
    labels = [0, 0]
    tuples = [0, 0]
    all_labels = primes = 0
    for n in range(low+(5-low)%24, low+2**22, 24):
        v = codes[n%modulus]
        if v is None:
            continue
        all_labels += 1
        factors = fmpz(n).factor()
        primes += len(factors) == 1 and factors[0][1] == 1
        for i, (mask, degree) in enumerate(((31, 16), (127, 64))):
            if all((codes[int(q%modulus)] & mask) in (0, v & mask) for q, _ in factors):
                labels[i] += 1
                tuples[i] += degree**(len(factors)-1)
    assert (all_labels, primes) == (100563, 27008)
    assert labels == [28921, 27374] and tuples == [62896, 54464]
    print("Small labels, primes, qualifying counts, sign orbits",
          all_labels, primes, labels, tuples)


def small_norms(wheel):
    """Matched bit lengths and the same residue one in the two controls."""
    rng = Random(502973)
    for rank in (2, 4):
        poly = polynomial(RADICANDS[:rank])
        scale = 30030 if rank == 2 else 15613828230
        disc = abs(poly.resultant(poly.derivative()))
        assert pow(fmpz(scale), disc.bit_length(), disc) == 0
        terms = [int(c)*scale**(poly.degree()-i) for i, c in enumerate(poly.coeffs())]
        norm = fmpz_poly(terms)(1+scale*X)
        generated, controls = [], []
        for t in range(32, 32+4096):
            n = norm(t)
            bits = n.bit_length()
            lo = ((1 << (bits-1))-2)//scale+1
            hi = ((1 << bits)-2)//scale+1
            other = fmpz(scale*rng.randrange(lo, hi)+1)
            assert other.bit_length() == bits and other%scale == n%scale == 1
            generated.append(n)
            controls.append(other)
        for data in (generated, controls):
            level = data
            while len(level) > 1:
                level = [a*b for a, b in zip(level[::2], level[1::2])]
            strikes = level[0].gcd(wheel)
            remaining = [n for n in data if n.gcd(strikes) == 1]
            if rank == 2:
                marked = sum(n.is_prime() for n in remaining)
                expect = (980, 391) if data is generated else (770, 297)
            else:
                marked = sum(n.is_probable_prime() for n in remaining)
                expect = (1562, 107) if data is generated else (805, 41)
            assert (len(remaining), marked) == expect
            print("Rank, generated, remaining, prime (rank 4 probable)",
                  rank, data is generated, len(remaining), marked)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    primes = list(small_primes(BOUND))
    wheel = fmpz.primorial_ui(BOUND)
    assert wheel.bit_length() < 6_000_000
    exceptional = full_degree(wheel)
    residue_constants((5, 7), primes, exceptional)
    codes = residue_constants((5, 7, 11, 13), primes, exceptional)
    observed(codes)
    small_norms(wheel)
    print("CPU seconds", round(process_time()-start, 4))
