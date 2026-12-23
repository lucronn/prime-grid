"""Moment certificates for short rounding draws in both GFN squares."""

from fractions import Fraction as F
from itertools import product
from math import comb, factorial, prod

from gfn_dither_table import FIELD, BIN
from gfn_pair_envelope import (DELTA, GUARD, LARGE, N, Q, SMALL, SPAN_RISK, TABLE,
                               exponential_lower)


SLOTS = 2*N*((1 << 20)+683)
DISTANCE = F(538817, 100)
VAR = F(250031, 1_000_000)
BOUND = F(200004, 100000)


def parameters():
    """One outward rounding covers both exact bytes and binned prime-field values."""
    m = 1+DELTA+F(64002, SMALL)
    assert 2*(m-1)*TABLE < 1
    assert FIELD == BIN*TABLE+1
    for rho in (F(1, TABLE), F(1, TABLE)+F(1, FIELD)):
        assert rho == F(1, TABLE) or F(BIN+1, FIELD) < rho
        gamma = rho + 4*rho**2
        second = F(1, 4)+rho**2+m*m*rho
        incoming = N*(2*m/SMALL+F(1, SMALL**2))
        distance = GUARD*F(Q, LARGE**2)-2*m*m-N*gamma-incoming
        assert distance >= DISTANCE and 4*second**2 <= VAR
        assert 2*(m*m+gamma) <= BOUND
        print("Distance, variance, centered bound", float(distance), float(4*second**2),
              float(2*(m*m+gamma)))


def moments(count, degree):
    """EGF majorant for sums of count centered contributions."""
    result = [F(1), F(0)]
    powers = [BOUND**i for i in range(degree)]
    for j in range(2, degree+1):
        derivative = sum(comb(j-1, i)*powers[j-2-i]*result[i] for i in range(j-1))
        result.append(count*VAR*derivative)
    return result


def remainder(x, k):
    """Upper bound on the order-k tail divided by x^k, with a geometric tail."""
    assert 0 <= x < 42+k
    return (sum(x**i/factorial(i+k) for i in range(41))
            +x**41/factorial(41+k)/(1-x/(42+k)))


def log_bound(count, k, t):
    # The local contributions have only k-wise independence. Stop at k,
    # using the deterministic upper bound t*count*BOUND in the remainder.
    assert k % 2 == 0
    m = moments(count, k)
    lower = sum(m[i]*t**i/factorial(i) for i in range(2,k))
    return lower + m[k]*t**k*remainder(t*count*BOUND, k)


def groups():
    t = F(1, 50)
    for g, degree in ((128, 4), (256, 6)):
        groups = N//g
        assert g*groups == N and groups % 2 == 0
        ordinary = log_bound(g, degree, t)
        self_pair = log_bound(g//2, 2, t)
        exponent = t*DISTANCE-(groups//2)*ordinary-2*self_pair
        # Round the exponent down before certifying the final exponential.
        lower = F(int(exponent*1000), 1000)
        risk = SLOTS/exponential_lower(lower, 130)
        assert risk < SPAN_RISK
        print("Group, words, exponent, risk upper, fresh bytes", g, degree,
              float(exponent), float(risk), 2*groups*degree)


def parity_groups():
    """Charge every coefficient in the original parity-assisted campaign."""
    import gfn_dither as old
    import gfn_dither_refresh as refresh

    refresh.bounds()
    assert old.N == N and old.TABLE == TABLE and old.DELTA == DELTA
    assert (old.LOW << 8)**4 == SMALL and (old.HIGH << 8)**4 == LARGE
    assert F(3*old.Q+LARGE, SMALL-1) < 45_999*SMALL
    m = 1+DELTA+F(46_001, SMALL)
    rho = F(1, TABLE)
    # The smaller m and exact uniform words satisfy the same moment bounds.
    incoming = N*(2*m/SMALL+F(1, SMALL**2))
    distance = old.GUARD*F(old.Q, LARGE**2)-2*m*m-N*(rho+4*rho**2)-incoming
    assert distance > 7437
    states = 2_000_000*333_192_838 + 4_000_000*(1 << 20) + 640_000_000*683
    assert states == 671_017_100_000_000
    for g, degree, t in ((128, 4, F(25, 1000)), (256, 6, F(26, 1000))):
        exponent = t*distance-(N//(2*g))*log_bound(g, degree, t)-2*log_bound(g//2, 2, t)
        lower = F(int(exponent*1000), 1000)
        risk = 2*N*states/exponential_lower(lower, 220)
        assert risk < F(1093, 10**23)
        print("Parity group, exponent, full union upper", g, float(exponent), float(risk))


def global_polynomial():
    m = moments(N//2, 128)
    risks = {r:SLOTS*m[r]/DISTANCE**r for r in range(2, 129, 2)}
    first = min(r for r in risks if risks[r] < SPAN_RISK)
    assert first == 90 and min(risks, key=risks.get) in range(106, 114)
    for r in (88, 90, 108, min(risks, key=risks.get), 128):
        print("Moment, fresh bits, union upper", r, 2*r*21, float(risks[r]))
    # Reuse the 31-bit field sampler with an explicit rejection allowance.
    proposals = 216
    rejected = proposals-2*first+1
    assert (1 << 31)-FIELD < 1 << 24
    exhausted = 683*F(comb(proposals, rejected), 128**rejected)
    assert risks[first]+exhausted < SPAN_RISK
    print("Binned prime-field seed bytes, span exhaustion", 4*proposals, float(exhausted))


def small():
    """Exact self-pair and two-group moments over the four-element field."""
    def evaluate(coefficients, x):
        result = 0
        for c in reversed(coefficients):
            a = result
            result = (a if x&1 else 0) ^ (((a<<1) ^ (7 if a&2 else 0)) if x&2 else 0) ^ c
        return result

    # Ideal errors times 16, with both possible roundings within one unit.
    def values(digit, u):
        return {digit-16*((digit+4*u+e)//16) for e in (-1, 0, 1)}

    def edge(i, j, sign):
        return [[2*max(sign*x*y for x in values(i,a) for y in values(j,b))
                 for b in range(4)] for a in range(4)]

    pairs = [edge(i,j,sign) for i,j,sign in ((-1,8,1),(5,11,-1),(4,7,-1),(8,9,-1))]
    def totals(rows):
        cross = self_pair = 0
        for a in rows:
            self_pair += (pairs[0][a[0]][a[3]]+pairs[1][a[1]][a[2]])**2
            for b in rows:
                cross += sum(pair[a[i]][b[-i % 4]] for i,pair in enumerate(pairs))**4
        return F(self_pair,len(rows)), F(cross,len(rows)**2)

    direct = totals(list(product(range(4),repeat=4)))
    for count in (3, 4):
        rows = [tuple(evaluate(c,x) for x in range(4)) for c in product(range(4),repeat=count)]
        assert len(set(rows)) == 4**count
        observed = totals(rows)
        assert (direct == observed) == (count == 4)
        print("Small word count, self second and paired fourth", count, *observed)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable risk checks")
    parameters()
    groups()
    parity_groups()
    global_polynomial()
    small()
