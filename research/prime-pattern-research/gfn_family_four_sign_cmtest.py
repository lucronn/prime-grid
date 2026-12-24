"""Two rational-abscissa consistency checks for the signed norm candidates."""

from math import gcd

from flint import arb, ctx, fmpz

from gfn_family_four_dual_norm import CURVES, candidate, ladder


def checks(p, t, k):
    # The abscissa 2 has right side 6 on y^2=x^3-x.
    chi = 1 if p % 3 == 1 else -1
    small = abs(t+1-chi)
    large = abs(k-t)
    shifted = k+1-chi
    assert min(small, large, shifted) > 0
    x, z = ladder(small, 2, CURVES[0], p)
    u, v = ladder(large, 2, CURVES[0], p)
    r, s = ladder(shifted, 2, CURVES[0], p)
    # A vanishing pair is invalid as a projective point.
    valid_small = any((x, z))
    direct = any((u, v)) and (u*z+v*x) % p == 0
    sparse = any((r, s)) and ((2*r*x*z)**2+(s*(x*x-z*z))**2) % p == 0
    return chi, valid_small and direct, valid_small and sparse


def main():
    totals = {1: [0]*5, -1: [0]*5}
    for m in (4, 8):
        for s in range(1, 13):
            for a in range(1, 7):
                for b in range(1, 6):
                    if s*a % 2 or gcd(a, b) != 1:
                        continue
                    k = (s*s*abs(a*a-2*b*b))**m
                    for sign in (-1, 1):
                        p, traces, f = candidate(s, a, b, m, sign)
                        if f**8 <= 256*p:
                            continue
                        t = traces[0]-1
                        assert k == traces[0]-traces[1]
                        prime = bool(fmpz(p).is_prime())
                        chi, direct, sparse = checks(p, t, k)
                        euler = pow(3, (p-1)//2, p) == chi % p
                        assert not prime or (direct and sparse and euler)
                        for i, flag in enumerate((True, prime, direct, sparse, euler)):
                            totals[chi][i] += flag
    print("Symbol, entered, prime, direct, sparse, Euler", totals)
    ctx.prec = 128
    p = arb(10)**99_999_999
    lower = ((p.sqrt()-1)**2/4).log()/arb(2).log()
    assert 332_192_804 < lower < 332_192_805
    print("Split generic log-degree lower bound", lower.str(18))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with checks enabled")
    main()
