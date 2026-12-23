"""Integer controls for three dense-quotient GCD screens."""

from math import gcd, isqrt
from random import Random
from time import process_time

from flint import arb, ctx, fmpz_poly

from proth_diffusion_fareypool import FIRST, SIZE, U
from proth_diffusion_fareysparse import ceiling, local_product


M = 2*U+1


def resultant(A, h, J, terms):
    """Independent polynomial resultant, with the rational power of two removed."""
    coeff = [0]*(J+1)
    residues = [0]
    mass = 0
    for e, c in terms:
        k = (J*e+h//2)//h
        assert 0 <= k <= J
        residues.append(J*e-h*k)
        coeff[k] += c << e
        mass += abs(c)
    B = fmpz_poly([1]+[0]*(J-1)+[A << h])
    P = fmpz_poly(coeff)
    raw = int(B.resultant(P))
    shift = h*max(0, P.degree())+min(residues)
    reduced, tail = divmod(raw << max(-shift, 0), 1 << max(0, shift))
    n = 1+(A << h)
    g = gcd(n, sum(coeff))
    assert tail == 0 and reduced % g == 0
    assert abs(reduced) <= (A*mass)**J << (max(residues)-min(residues))
    if not reduced:
        assert g == n
    return reduced


def expand(weights, constant, r, b):
    """Polynomial division by 2^r+b, including the signed floor correction."""
    correction = constant
    terms = []
    for e, c in weights:
        k, tail = divmod(e, r)
        terms.extend((e-j*r, c*(-b)**(j-1)) for j in range(1, k+1))
        correction += c*(-b)**k << tail
    terms.append((0, correction//((1 << r)+b)))
    return terms


def fold(A, h, terms):
    """Multiply by A before reducing the high terms modulo n."""
    return [(e-h, -c) if e >= h else (e, A*c) for e, c in terms]


def controls():
    rng = Random(2026121804)
    trials = hits = zeros = exceptions = 0
    for h in (7, 13, 31, 63, 101, 127):
        for i in range(120):
            s = rng.choice((1, 7, 13, 3073))
            t = rng.choice((0, h, rng.randrange(h+1)))
            r = rng.randint(4, h)
            a, b, m = (rng.randint(-13, 13) for _ in range(3))
            c = rng.randint(1, 13)
            if i == 0 and h == 7:
                s, t, r, a, b, m = 1, 0, 6, -1, 15, 1
            A = 29*s*s
            n = (A << h)+1
            D = (1 << r)+b
            Q = ((1 << t)+a)**2+58
            F, R = divmod(m*n+Q, D)
            J = rng.randint(1, 7)
            g = gcd(n, F)
            terms = expand([(h, m*A), (2*t, 1), (t, 2*a)], m+a*a+58, r, b)
            assert F == sum(c0 << e for e, c0 in terms)
            E = resultant(A, h, J, fold(A, h, terms))
            assert E % g == 0
            small = fold(A, h, [(2*t, 1), (t, 2*a), (0, a*a+58-R)])
            W = resultant(A, h, J, small)
            assert W % gcd(n, D*F) == 0
            if (Q-R) % n == 0:
                assert n//g == D//gcd(D, m+Q//n)
                exceptions += int(1 < g < n)
            bare, remainder = divmod(m*n+a, D)
            k, tail = divmod(h, r)
            correction = (m+a+(m*A*(-b)**k << tail))//D
            polynomial = sum((-b)**j << ((k-1-j)*r) for j in range(k))
            assert ((bare-correction) << (k*r)) % n == -m*polynomial % n
            if a == remainder:
                assert n//gcd(n, bare) == D//gcd(D, m)
            else:
                assert (a-remainder) % gcd(n, bare) == 0
            divisor = c*n+b
            quotient, rem = divmod(m*n+Q, divisor)
            Y = 1 << (2*t-h) if 2*t >= h else 0
            delta = c*A*quotient-Y
            assert delta*divisor == c*A*(m*n+Q-(Y << h)-rem)-(c+b)*Y
            assert abs(delta) <= 1 << 70
            V = resultant(A, h, J, [(max(0, 2*t-h), int(Y > 0)), (0, delta)])
            assert V % gcd(n, quotient) == 0
            assert resultant(A, h, J, [(0, 1), (h, A)]) == 0
            trials += 1
            zeros += sum(v == 0 for v in (E, W, V))
            hits += int(1 < g < n)
    assert exceptions > 0
    print("Tuples, translated splits, exceptional splits, zero resultants",
          trials, hits, exceptions, zeros)


def target():
    last = FIRST+6*(SIZE-1)
    assert 29*last**2 < 2**63 and last < 29**6
    assert all(gcd(M, k) == 1 for k in range(1, 12, 2))
    initial = local_product()
    for B in (64, 14_000):
        cutoff = isqrt(2*M*(B+130))+1
        bound = ceiling(cutoff, initial)
        assert bound < arb("0.5")
        print("Affine denominator B, cutoff, conditional bound", B, cutoff, bound.str(12))
    threshold = 6_200_000
    k = M//threshold
    assert k == 53 and 2*k*M*(193+16*k) < threshold**2
    bound = ceiling(threshold+2, initial)
    assert bound < arb("0.5")
    print("Bare quotient cutoff, conditional bound", threshold+2, bound.str(12))
    for B, threshold, cutoff in ((64, 7_000_000, 97_000_000),
                                 (2048, 18_000_000, 155_000_000)):
        k = 2*M//threshold
        H = (k+1)*B+210
        assert k <= 94 and 4*M*(threshold+130) < cutoff**2
        assert 12*k*M*M*H < cutoff**3 and 2*cutoff < M
        assert SIZE == 2**26 and M+1 < 2**29 and cutoff < 2**28
        bits = 3*B+200
        exponent = 26+58+3*B+6+28+26+1-bits
        assert exponent == -55
        bound = ceiling(bits, initial)+arb(2)**exponent
        print("Translated B, max k, cutoff, catalogue bits, conditional bound",
              B, k, cutoff, bits, bound.str(12))
    s = FIRST+6*10
    A = 29*s*s
    witness = 128*A+1
    assert (witness+58).bit_length() < U and (2*A).bit_length() < U-3
    g = gcd(witness, pow(2, U, witness)-8)
    assert g == 31
    for u in (41, 63, 127, 255, 511, 1023):
        z = 1 << u
        n = 1+2*A*z*z
        F = (n+58)//(z+8)
        assert F == 2*A*(z-8) and F.bit_count() == u-3
        assert gcd(n, F) == gcd(witness, z-8)
    print("Target s, quotient popcount, witness, gcd", s, U-3, witness, g)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    controls()
    target()
    print("Internal CPU", process_time()-start)
