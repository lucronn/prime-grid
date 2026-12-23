"""Verify constants, symbolic identities, and the computed parity of the quartic columns."""

from math import isqrt
from random import Random

from flint import arb, fmpz_poly

from proth_eta import COUNT, EXPONENT, MASK, special_multipliers
from proth_eta_erasure import selected, trial_support
from proth_eta_histogram import MODULI, pack
from proth_eta_strips import progressions


def constants():
    r = (EXPONENT+1)//4
    u = (EXPONENT+30)//3
    e = u-r-2
    assert 4*r-1 == EXPONENT and u == 110_730_945
    assert e == 27_682_741 and 3*e-21 == r
    assert (e+1)//2 == 13_841_371 and (e+1) % 2 == 0
    assert 2*((e+1)//2)+6 < r
    assert 2*(e+1)+8 < r
    assert isqrt(isqrt((3*COUNT-1)//8)) == 70
    # All numerical inequalities below hold already at S >= 2^100.
    assert e >= 100
    assert 48*100**3 < 16*399**2*199//10
    assert 48*100**3 < 8*399**2*392//10
    print("Exponent, modulus exponent, exponent in the count of columns", EXPONENT, u, (e+1)//2+2)


def identities():
    """Start with a factor pair satisfying the low congruences but arbitrary high carry."""
    rng = Random(20261217)
    for _ in range(800):
        e = rng.randrange(50, 201)
        scale = 1 << e
        q = 1 << (3*e-21)
        c = rng.choice((-1, 1))
        s = rng.randrange(1, isqrt(2*scale)+1)*rng.choice((-1, 1))
        j = rng.randrange(1, 2*scale)
        u = -c*s*j % scale
        k = (c*u+s*j)//scale
        y = c*(q//scale)*s*s+4*q*u-j
        a = c+q*(4*scale*j-2*s)
        b = c+q*(4*scale*y+2*s)
        assert (a*b-1) % (4*q*scale)**2 == 0
        first = 4*scale*j-2*s
        second = 4*c*s*s+16*scale*u
        assert b == c-first*q+q*q*second
        assert (a*b-1)//(q*q) == 16*scale**2*(k-j*j)+q*first*second
        # Compare the exact scaled M identity without assuming h is integral.
        num = (a*b-1)//(q*q)-16*q*scale**2*(4*j*u+c*k*s)
        assert num == 16*scale**2*(k-j*j)-q*(48*s*u*scale+8*c*s**3)
        assert (-4*j*u-c*k*s-3*c*k*s) % scale == 4*c*s*(j*j-k) % scale
    print("Scaled identities checked", 800)


def large_offsets():
    """Check the edge of the stated range on independent finite graphs."""
    r = 300
    m = 4*r-1
    unit = 1 << r
    base = 1 << ((m+30)//3)
    scale = base//(4*unit)
    end = isqrt(2*scale)
    bound = 1 << 22
    magnitudes = [71, 72, 73, bound-1, bound, bound+1, end//2, end-1, end]
    for value in magnitudes:
        for s in (value, -value):
            for c in (1, -1):
                x = (c-2*s*unit) % base
                assert not list(progressions(x, m, 26))
    print("Boundary columns checked", 4*len(magnitudes))


def contribution():
    mask = MASK.read_bytes()
    trial = trial_support()
    excluded = special_multipliers()
    rows = [0]*len(MODULI)
    unresolved = []
    kept = 0
    for s in range(1, 71):
        h = 8*s**4
        assert h < 3*COUNT
        if h % 3 != 2:
            continue
        kept += 1
        t = (h-2)//3
        if mask[t//8] >> (t % 8) & 1:
            assert t in excluded
        if selected(trial, t):
            unresolved.append((s, t, h))
        # Reconstruct label residues from the product modulo 3q only.
        for i, q in enumerate(MODULI):
            mod = 3*q
            v = s*pow(2, (EXPONENT+1)//4, mod)
            product = (1-2*v+2*v*v)*(1+2*v+2*v*v)
            residue = ((product-1)*pow(2, -EXPONENT, mod)-2) % mod
            assert residue == 3*(t % q)
            rows[i] ^= 1 << (residue//3)
    assert kept == 47
    assert unresolved == [(65, 47_601_666, 142_805_000)]
    # Check the two integer factors as base-Q digits, including the borrow.
    q = fmpz_poly([0, 1])
    left = 8449*q*q+(q-130)*q+1
    right = 8450*q*q+130*q+1
    assert left*right == 1+71_402_500*q**4
    r = (EXPONENT+1)//4
    for bits, coefficient, digits in ((EXPONENT, 142_805_000, 100_000_008),
                                      (2*r, 8450, 50_000_004)):
        for delta in (-1, 1):
            log = (arb(2).log()*bits+arb(coefficient+delta).log())/arb(10).log()
            assert digits-1 < log < digits
    print("Resolved special case (s, label, h)", unresolved)
    assert pack(rows).hex() == "c4b9178800142612000004414470c41948980030148000094400000001080421"
    print("Full-size pairs, packed bytes", kept, pack(rows).hex())


if __name__ == "__main__":
    constants()
    identities()
    large_offsets()
    contribution()
