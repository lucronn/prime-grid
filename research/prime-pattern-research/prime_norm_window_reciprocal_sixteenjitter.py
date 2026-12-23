"""Check a table shared by every local fold, including dependent carry histories."""

from fractions import Fraction as F
from math import ceil, isqrt, prod
from random import Random

from prime_norm_window_reciprocal_sixteenfold import (
    B, H, M, U, convolve, corrected_rows, local_fold, value,
)

N = 2*M
GROUP = 256
S = 1 << 24
FIELDS = (4_194_304_001, 4_076_863_489, 3_942_645_761)
Q = prod(FIELDS)
CAP = 2_200_000
STEPS = 332_192_807
RISK = F(125, 10**35)


def log_lower(x):
    """The first eight positive terms of 2 atanh((x-1)/(x+1))."""
    z = (x-1)/(x+1)
    assert 0 < z < 1
    return 2*sum(z**j/j for j in range(1, 16, 2))


def check_bound(k, exponent, ambiguous, deviation):
    levels = 1 << k
    assert B % (128*S*levels) == 0
    assert B//(64*S*levels) > 3
    # The first tilt is exactly 8192, slightly below the optimum.
    first = 16*13*log_lower(F(2)) - 8191*F(N, GROUP*S)
    mean = F(16*GROUP, levels)
    second = ambiguous*log_lower(ambiguous/mean)-ambiguous+mean
    bias = F(65, 128*levels)
    variance = N*(F(1, 8)+bias**2)
    bound = 2*(1+bias**2)
    third = deviation**2/(2*(variance+bound*deviation/3))
    assert min(first, second, third) >= exponent
    drift = N*(F(2, B)+F(1, B**2))+2*F(129, B)*(1+F(1, B))+F(129, B)**2
    assert drift < 1
    limit = ceil(N*bias**2+deviation+2*ambiguous+2)
    # A positive Taylor partial sum gives a strict upper bound on exp(-h).
    term = total = F(1)
    for i in range(1, 191):
        term *= F(exponent, i)
        total += term
    risk = 2*CAP*STEPS*(2*(2*N+1)+2)/total
    print("k, h, exponents, coefficient ceiling, queue risk", k, exponent,
          *(round(float(c), 5) for c in (first, second, third)), limit, f"{float(risk):.6g}")
    return limit, risk


def certify():
    assert all((p-1) % 2**24 == 0 and all(p % d for d in range(2, isqrt(p)+1))
               for p in FIELDS)
    limit, risk = check_bound(4, 128, 552, 16_454)
    assert limit == 25_926 and 2*limit*B**2 < Q < 2**96 and risk < RISK
    narrow = 2_130_706_433
    assert (narrow-1) % 2**24 == 0 and all(narrow % d for d in range(2, isqrt(narrow)+1))
    two_wide = FIELDS[0]*FIELDS[1]*narrow
    assert two_wide < 2*limit*B**2 < 2*two_wide
    small, risk = check_bound(3, 128, 915, 16_649)
    assert Q < 2*small*B**2 < 2*Q and risk < RISK
    alternate, risk = check_bound(6, 90, 199, 13_734)
    assert 2*alternate*B**2 < two_wide and risk < F(4, 10**17)
    print("centered capacities in radix squared", Q/(2*B**2), two_wide/(2*B**2))


def threshold(t, s, k=4):
    assert 0 <= s < S and 0 <= t < 1 << k
    return ((128*S*t+64*S+2*s+1-S)*B) >> (31+k)


def table(rng, m):
    out = []
    for _ in range(2):
        for start in range(0, m, GROUP):
            s = rng.randrange(S)
            out.extend(threshold(rng.randrange(16), s) for _ in range(min(m-start, GROUP)))
    return out


def recode(diags, top, theta):
    """Compare local shifts with the canonical digits of the same fixed integer."""
    assert -128 <= top <= 127 and max(map(abs, diags)) <= B+1024
    v = [(t+H)//B for t in diags]
    alpha = [(t+r)//B for t, r in zip(diags, theta, strict=True)]
    d = [t-B*b+prev for t, b, prev in zip(diags, v, [0]+v[:-1])]
    x = [t-B*a+prev for t, a, prev in zip(diags, alpha, [0]+alpha[:-1])]
    d.append(top)
    x.append(top+alpha[-1]-v[-1])
    assert value(d) == value(x) and abs(x[-1]) <= 129 and max(map(abs, x[:-1])) < B
    carry = prev_v = prev_h = count = 0
    for i, r in enumerate(theta):
        new_carry, a = divmod(d[i]+carry, B)
        assert new_carry in (-1, 0)
        h = (a-carry-prev_v+r)//B
        assert h in (0, 1) and h == alpha[i]-v[i]-new_carry
        assert x[i] == a-B*h+prev_h
        count += h != (a+r)//B
        carry, prev_v, prev_h = new_carry, v[i], h
    assert x[-1] == d[-1]+carry+prev_h
    return d, x, count


def adversarial():
    # Four different local histories for one threshold. Force differences at
    # all three sites where a floor can depend on the previous coefficient.
    checks = hits = 0
    for s in (0, 1, S//2, S-2, S-1):
        for t in (0, 1, 7, 8, 14, 15):
            theta = [threshold(4, s), threshold(t, s)]
            for delta in range(-3, 4):
                a = B-theta[1]+delta
                for top in (-128, 127):
                    # Keep one common integer for histories whose first digit
                    # is zero. The fourth history uses first digit B-1.
                    for shift in (-1, 0, 1, 2):
                        low = B-1 if shift == 2 else 0
                        diags = [low-shift*B, a+shift]
                        _, x, count = recode(diags, top, theta)
                        assert value(x) == low+a*B+(top-(diags[-1]+H)//B)*B**2
                        assert count == int((delta+shift)//B != delta//B)
                        assert convolve(x, x)[-1] == x[-1]**2
                        hits += count
                        checks += 1
    print("threshold edge histories, changed floors", checks, hits)
    assert hits > 0


def chains():
    rng = Random(166096404)
    steps = digits = nonzero = 0
    for m in (23, 41, 65, 257):
        theta = table(rng, m)
        length = 16*B**m
        for u in (3, U):
            modulus = length**2+u*length+1
            for sign in (-1, 1):
                x = [rng.randrange(-H, H) for _ in range(2*m)]+[sign*127]
                for f in (6, 1, 3, 1):
                    raw = convolve(x, x)
                    assert value(raw) == value(x)**2
                    assert max(map(abs, raw))*2 < Q
                    y, _, top = corrected_rows(raw, m, u, f)
                    # Split each term independently with a single division
                    # by B², then recover its low and middle balanced parts.
                    parts = [divmod(t+H*B+H, B**2) for t in y[:2*m]]
                    diag = [0]*(2*m+2)
                    for i, (high, remainder) in enumerate(parts):
                        diag[i] += remainder % B-H
                        diag[i+1] += remainder//B-H
                        diag[i+2] += high
                    d, new, _ = recode(diag[:-2], top, theta)
                    assert d == local_fold(raw, m, u, f)
                    assert (length*value(new)-f*16**4*value(x)**2) % modulus == 0
                    steps += 1
                    digits += len(new)
                    nonzero += new[-1] != 0
                    x = new
    print("shared-table chain steps, digits, nonzero tops", steps, digits, nonzero)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions for the proof replay")
    certify()
    adversarial()
    chains()
