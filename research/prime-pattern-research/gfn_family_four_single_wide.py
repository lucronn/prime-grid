"""Capacity, centered carry and tile cost of a single wide fourth-power field."""

from fractions import Fraction
from math import ceil, isqrt, prod
from pathlib import Path
from random import Random
from time import perf_counter, process_time


N = 1 << 21
R = 1 << 32
M = 1 << 16
SCALE = M*R
LOW, HIGH = (4*z**4 for z in (589_415_146_570, 640_079_089_663))
WIDE = (2_113_929_217, 2_130_706_433)


def prime(q):
    return q % 2 == 1 and all(q % d for d in range(3, isqrt(q)+1, 2))


def center(x, q):
    return (x+q//2) % q-q//2


def nearest(x, q):
    return (2*x+q)//(2*q)


def multiplier(value, q):
    """Smallest positive multiplier making the input scale a square."""
    assert value % q
    k = 1
    while pow(k*value, q//2, q) != 1:
        k += 1
    return k


def inventory():
    fields = [1+(i << 19) for i in range(2105, 1999, -1) if prime(1+(i << 19))]
    assert len(fields) >= 11 and fields[10] == 1_053_818_881
    ten = prod(fields[:10])
    assert ten*fields[10] < 10_953*HIGH**2
    for ratio in (10_900, 10_953):
        print("Ratio and minimum last modulus", ratio, (ratio*HIGH**2+ten-1)//ten)
    for q in WIDE:
        assert prime(q) and (q-1) % (2*N) == 0
        print("Wide field, minimum and maximum Q/C²", q, ten*q/HIGH**2, ten*q/LOW**2)
    assert ten*WIDE[0] < 10_953*HIGH**2 <= ten*WIDE[1]
    assert 3*ten*WIDE[1]+LOW < 64_000*LOW*(LOW-1)
    left = fields[5:10]
    assert all((q-1) % (2*N) for q in left)
    return left, fields[:5]+[WIDE[1]]


def transfer(left, wide, parts, term):
    """Find a signed-word failure before centering the first transfer."""
    row = [center(R**2*w*pow(prod(left)*term, -1, wide), wide) for w in parts]
    bound = sum(abs(w)*(q//2) for w, q in zip(row, left, strict=True))
    assert bound//R+wide//2 < R//2
    rng = Random(20261223421)
    for _ in range(1024):
        words = [rng.randrange(-(q//2), q//2+1) for q in left]
        numerator = sum(x*w for x, w in zip(words, row, strict=True))
        low = center((2-wide)*numerator, R)
        sent = (numerator-low*wide)//R
        assert (sent*R-numerator) % wide == 0 and abs(sent) < R//2
        raw = -(wide//2) if sent > 0 else wide//2
        if abs(raw-sent) > R//2:
            assert abs(raw-center(sent, wide)) < R//2
            assert ((raw-sent) % R-(raw-sent)) % wide != 0
            print("Stress words, raw, transfer, uncorrected difference", words, raw, sent, raw-sent)
            return
    raise AssertionError("No transfer counterexample found")


def carry(left, right):
    s, t = prod(left), prod(right)
    parts = []
    for q in left:
        base = s//q
        parts.append(base*multiplier(R*(N//8)*base, q))
    weights = []
    for q in right:
        base = ((q-1)//M)*(t//q)
        weights.append(multiplier((N//8)*s*base, q))
    term = weights[-1]*((right[-1]-1)//M)*(t//right[-1])
    transfer(left, right[-1], parts, term)

    # Centered input and transfer words permit one signed difference per field.
    left_mass = sum(q//2 for q in left)
    mass = sum(q//2 for q in right)
    assert left_mass < R and max(left)//2+max(right)//2 < R//2
    assert all((q//2)**2+q < R*q < 1 << 63 for q in right)
    radius = sum((q//2)*w for q, w in zip(left, parts, strict=True))
    bound = Fraction(495, 1000)+Fraction((HIGH+1)*radius, s*t)
    alpha_max = ceil(M*bound+Fraction(sum(weights), 2))
    error = Fraction(mass, 2*SCALE)+Fraction(alpha_max, 2*R)
    height = ceil(3*bound*t/LOW+error+1)
    assert alpha_max < M//2 and mass+alpha_max+2*height < R
    assert alpha_max*(ceil(Fraction(3*t, M*LOW))+1) < R//2
    assert error+Fraction(height, LOW) < Fraction(4, M)
    assert N*(2*height*LOW+height**2)*10**10 < LOW**2
    print("Right multipliers, lift bound, projection error, carry", weights, alpha_max,
          float(error), height)

    coeffs = [k*(t//q) for k, q in zip(weights, right, strict=True)]
    rng = Random(20261223422)
    edge = int(bound*t)
    samples = [0, 1, -1, edge, -edge, edge-1, 1-edge]
    samples.extend(rng.randint(-edge, edge) for _ in range(256))
    checks = 0
    for radix in (LOW, HIGH):
        for a in (1, 3):
            whole = nearest(a*t*R, M*radix)
            psi = [nearest(-a*w*SCALE, M*radix) for w in coeffs]
            peak = sum(abs(w)*(q//2) for w, q in zip(psi, right, strict=True))
            assert peak+SCALE < 1 << 63 and max(map(abs, psi))+max(right)//2 < R//2
            for d in samples:
                v = [center(-M*d*pow(w, -1, q), q)
                     for w, q in zip(coeffs, right, strict=True)]
                alpha = center(sum(k*x for k, x in zip(weights, v, strict=True)), M)
                assert abs(alpha) <= alpha_max
                assert alpha*t-sum(w*x for w, x in zip(coeffs, v, strict=True)) == M*d
                estimate = alpha*whole*M+sum(w*x for w, x in zip(psi, v, strict=True))
                assert abs(radix*estimate-a*d*SCALE) < 4*R*radix
                for draw in (4, 65532):
                    assert abs((estimate+draw*R)//SCALE) <= height
                checks += 1
    print("Exact lift and projection checks", checks)


def prices():
    # Pin the parity expressions that supply the source-level credit.
    folder = Path(__file__).parent
    pair = (folder/"gfn_discovery_even_pair.py").read_text()
    one = (folder/"gfn_discovery_even_one.py").read_text()
    parity = (folder/"gfn_discovery_parity_kernel.py").read_text()
    assert "(index&1)&(parity[index/2]^parity[index/2+(1u<<20)])" in pair
    assert "U sum = U(x.beta)<<{bits}" in one
    assert "(x.terms[7]^previous)&1" in parity and "next[index] = direct::emit" in parity

    # Four interior tiles per 16 words. Nonproducts cost half a product.
    for wide, high in ((1, 1), (2, 1), (2, 2)):
        for move in (0, 1):
            signed = (224+32*(wide-1)+32*(high-1)+(526-224-32*(1-move))/2)/4
            unsigned = (192+64*(high-1)+(622-192)/2)/4
            penalty = unsigned-signed
            assert penalty == 12-8*(wide-1)+8*(high-1)-4*move
            print("Wide, high, move, penalty, room at unit byte access",
                  wide, high, move, penalty, 8/2+3-penalty)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    cpu, wall = process_time(), perf_counter()
    carry(*inventory())
    prices()
    print("CPU and wall seconds", process_time()-cpu, perf_counter()-wall)
