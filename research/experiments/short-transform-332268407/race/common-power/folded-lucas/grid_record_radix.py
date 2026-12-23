"""Check the small-radix carry bounds without constructing a full-size candidate."""
from math import isqrt
from time import process_time

from flint import ctx, fmpz

from grid_record_neighbor import SHIFTED_P, SHIFTED_S
from grid_record_midpoints import FINAL

T = 91_230_000


def bounds(p, s, t, square_bits):
    """All upper bounds on positive magnitudes are strict powers of two."""
    b, v = p-t, s-t
    assert p % 2 == s % 2 == 1 and b > 0 and s-p >= 6 and (s-p) % 3 == 0
    assert v+b+1 < 2*v and (v+b+1) % 2
    top = v+square_bits
    ell = top+2*b
    assert 2*top <= t-2 and ell+4 <= t
    zeta = 2*v+4*b-t
    assert zeta > 0 and zeta % 7
    assert 2*v > zeta and v+b+1 > zeta
    k_bits = 3+(2*ell-t+1)//2
    n_bits = 5+2*ell-t
    terms = (2*n_bits, 3*k_bits, top+k_bits+n_bits, 1+top+b+2*k_bits,
             1+ell+n_bits, top+ell+k_bits)
    assert max(terms)+3 <= t
    return b, v, ell, zeta, k_bits, n_bits, max(terms)


def discriminants(p, s, t, a):
    """Enumerate the possible nonzero-remainder carries and check the factor quadratic."""
    bounds(p, s, t, (a*a).bit_length())
    h = 1 << t
    w = 1 << (p-t)
    v = a*a << (s-t)
    leading = v*w*w
    n = v*h*(h*w-1)**2-1
    assert n == ((a*((1 << p)-1))**2 << s)-1
    limit = isqrt(64*leading**2//h)
    for carry in range(-limit, limit+1):
        difference = v+carry*h
        product = h*leading-2*v*w-carry
        assert h*h*product+h*difference-1 == n
        delta = difference**2+4*product
        assert isqrt(delta)**2 != delta
    return 2*limit+1


def boundary():
    """An explicit forbidden pair at t=12 disappears at t=13."""
    p, s, a = 29, 35, 9
    n = ((a*((1 << p)-1))**2 << s)-1
    divisors = [1]
    for q, e in fmpz(n).factor():
        divisors = [d*int(q)**i for d in divisors for i in range(e+1)]
    for t in (12, 13):
        h = 1 << t
        hits = sorted(d for d in divisors if 1 < d < n and d % h in (1, h-1))
        assert hits == ([4097, n//4097] if t == 12 else [])
        print("Scaled t, proper signed residues", t, hits)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the replay")
    ctx.threads = 1
    start = process_time()
    print("Record b, v, upper L bits, zeta, upper k, n and term bits",
          bounds(SHIFTED_P, SHIFTED_S, T, (FINAL*FINAL).bit_length()))
    rows = ((101, 87, 88), (113, 97, 98), (127, 108, 109), (149, 126, 127))
    checked = sum(discriminants(p, p+6, t, a) for p, t1, t3 in rows
                  for t, a in ((t1, 1), (t3, 3)))
    print("Quadratic discriminants checked", checked)
    boundary()
    print("CPU seconds", round(process_time()-start, 3))
