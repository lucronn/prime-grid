"""Nested order-3 and power-of-two norms with a one-base proof and finite yield bounds."""
from argparse import ArgumentParser
from math import factorial, isqrt
from random import Random

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import gcd, mpz, powmod

from grid_affine_depth import N, TWO
from grid_reciprocal_density import tree_product
from grid_strip_holdout import small_primes


# Dyadic mantissa bounds and the count of split primes through 2^33.
ROWS = [(256, 4590, 4609, 1_536_717), (512, 4336, 4344, 768_251),
        (1024, 4215, 4218, 383_871), (2048, 5876, 5878, 192_160)]


def parameters(degree, left, right):
    width, remainder = divmod(N, degree)
    free = width//3-2
    shift = width-free
    assert shift >= 2*(free+1)+1 and free > 12
    unit = 1 << (12*degree+remainder)
    assert 2*left**degree > 2*unit+1 and right**degree < 3*unit
    assert degree > 1 and degree & (degree-1) == 0 and right < 8192
    residue = next(u for u in range(1, 14, 2) if pow(2, shift, 7)*u % 7 == 2)
    first = ((left << (free-12))-residue+13)//14
    end = ((right << (free-12))-residue+13)//14
    assert (end-first).bit_length() >= free-15
    assert end-first > 1 << (free-16)
    return shift, free, residue, first, end


def split_screen(degree, expected):
    """Sieve all 3Dk+1 through 2^33, retaining the strike prime itself."""
    modulus = 3*degree
    flags = np.ones((1 << 33)//modulus+1, dtype=bool)
    flags[0] = False
    for p in small_primes(isqrt(1 << 33)):
        if p > 3:
            index = -pow(modulus, -1, p) % p
            flags[index::p] = False
            if p % modulus == 1:
                flags[(p-1)//modulus] = True
    primes = modulus*np.flatnonzero(flags)+1
    assert len(primes) == expected
    floors = int(((1 << 60)//primes).sum(dtype=np.int64))
    assert (floors+expected)*10*degree < 13*(1 << 60)
    # The all-integer progression bounds the sum before machine addition.
    assert (1+33*TWO.log())/(3*degree) < 1
    return primes


def draw(degree, design, screen):
    shift, free, residue, first, end = design
    rng = Random(2310)
    scale = powmod(2, shift, screen)
    proposals = 0
    while True:
        proposals += 1
        u = 14*rng.randrange(first, end)+residue
        value = powmod(scale*u, degree//2, screen)
        if gcd(value*(value-1)+1, screen) == 1:
            break
    assert u.bit_length() == free+1 and u % 2
    a = mpz(u) << shift
    assert a % 7 == 2
    assert gcd(powmod(a, degree, screen)-powmod(a, degree//2, screen)+1, screen) == 1
    return proposals, u


def deeper_screen(degree, design, u, primes):
    """Check the same draw against the full list in small product blocks."""
    a = mpz(u) << design[0]
    common = mpz(1)
    for start in range(0, len(primes), 32_768):
        modulus = mpz(int(tree_product(primes[start:start+32_768])))
        y = powmod(a, degree//2, modulus)
        # y^3+1=(y+1)n. The factors share no prime above 3.
        hit = gcd(powmod(y, 3, modulus)+1, modulus) // gcd(y+1, modulus)
        assert hit == gcd(y*(y-1)+1, modulus)
        common *= hit
    if degree == 512:
        p = 1_624_906_753
        assert common == p and fmpz(p).is_prime()
        y = pow(int(a), 256, p)
        assert y == 1_622_008_626 and (y*y-y+1) % p == 0
    else:
        assert common == 1
    print("Order, primes through 2^33, common factor product", 3*degree, len(primes), common)


def bounds(degree, free):
    log_two = TWO.log()
    level = (free-1024)//2
    early = 33*log_two
    error = arb(degree)/840*(1/early+2/early**2)
    assert arb("1.3")+(arb(level)/33).log()+error < 11
    assert arb("1.3")+(arb(4600)/33).log()+error < 8
    mean_extra = arb("0.3")*early+arb(degree)/840*((arb(4600)/33).log()+2/early)
    assert mean_extra < 25
    assert TWO**(2*level-free+16)*arb(23).exp() < TWO**-970
    assert arb(8)**66/factorial(66) < TWO**-110
    assert arb(8)**33/factorial(33) < TWO**-22
    assert (-arb(16)).exp() > TWO**-24
    print("Screen bits, reciprocal upper-rate bound, 14-draw probability ceiling, minimum draws")
    cutoffs = [28, 76, 256, 4600*256//degree]
    for bits in cutoffs:
        assert 66*(bits+degree.bit_length()-1)+7-(free-16) < -1000
        trial = bits*log_two
        if bits < 256:
            charged = 32*bits
            retained = 1-TWO**-22
        else:
            charged = 6*bits
            mu = 1+25/trial
            retained = 1-(6-mu-6*(6/mu).log()).exp()
        low = max(33, bits)*log_two
        high = (level-charged)*log_two
        assert high > 2*low
        log_gap = arb(degree)/840*((high/low).log()+2/low)
        repeat = degree**2*(trial+1)*TWO**-bits
        constant = low+log_gap+repeat
        harmonic = arb(degree)/840*(1/low+2/low**2)
        integral = low*(1+2*log_two-harmonic)
        total = 2*integral*(high+constant)/(2*low+constant)**2
        probability = (1/(retained*total)+TWO**-946)/(1-TWO**-80)
        probability *= 1+TWO**-100
        miss = 1-probability
        guesses = int((-log_two/miss.log()).ceil().unique_fmpz())
        assert miss**(guesses-1) > arb("0.5") > miss**guesses
        assert guesses > 14
        print(bits, (1/probability).str(12), (1-miss**14).str(12), guesses)


def controls():
    for t in (2, 4, 8, 16, 128, 256, 512, 1024):
        shift = 22 if t <= 16 else 4
        count = proven = 0
        for u in range(1, 1 << (shift//2-1), 2):
            a = u << shift
            if a % 7 != 2:
                continue
            y = a**t
            n = y*(y-1)+1
            assert n % (6*t) == 1 and n % 7 in (3, 6)
            assert pow(a, 3*t, n) == n-1 and pow(a, 2*t, n) != 1
            assert pow(a**3, t, n) == n-1
            assert (u**t)**2+u**t < 1 << (shift*t)
            prime = pow(7, (n-1)//2, n) == n-1
            assert prime == bool(fmpz(n).is_probable_prime())
            if prime:
                assert fmpz(n).is_prime()
            count += 1
            proven += prime
        print("Reduced t, labels, proven", t, count, proven)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--extended", action="store_true", help="screen the four draws through 2^33")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 192
    assert N*TWO.log() > 100_000_000*arb(10).log()
    assert (N+2)*TWO.log() < 100_000_001*arb(10).log()
    controls()
    for degree, left, right, expected in ROWS:
        design = parameters(degree, left, right)
        primes = split_screen(degree, expected)
        early = primes[primes < 1 << 28]
        proposals, u = draw(degree, design, mpz(int(tree_product(early))))
        print("Order, free bits, screen primes, proposals, u residue",
              3*degree, design[1], len(early), proposals, u % 1_000_000_007)
        if args.extended:
            deeper_screen(degree, design, u, primes)
        bounds(degree, design[1])
