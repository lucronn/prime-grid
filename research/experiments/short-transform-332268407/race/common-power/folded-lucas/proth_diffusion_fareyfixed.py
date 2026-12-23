"""Fixed XOR batches under independent equal-marginal winner flags."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
from math import exp, expm1
from time import process_time

from flint import arb, ctx


N = 15_875_415
K = 12
BITS = 35
MEAN = Fraction(7153, 4000)


def tiny():
    """Compare every decoder on six positions against each threshold bound."""
    n, k, words = 6, 2, 4
    p = Fraction(1, 7)
    guesses = list(combinations(range(n), k))
    scans = 0
    for code in combinations_with_replacement(range(words), n):
        success = defaultdict(Counter)
        for mask in range(1 << n):
            y = 0
            for i, column in enumerate(code):
                if mask >> i & 1:
                    y ^= column
            weight = 6**(n-mask.bit_count())
            for pair in guesses:
                if any(mask >> j & 1 for j in pair):
                    success[y][pair] += weight
        exact = Fraction(sum(max(hist.values()) for hist in success.values()), 7**n)
        sizes = sorted(code.count(column) for column in code)
        for t in range(k, n+1):
            low = sum(r <= t for r in sizes)
            bound = sum(min(1, Fraction(k, r))*(1-p)**(low-1)*p for r in sizes[:low])
            bound += sum(Fraction(k, r)*p*(1-p)**i for i, r in enumerate(sizes) if i >= low)
            f = (1-(1-p)**low)/(low*p) if low else 1
            bound += k*n*p**2/2 + words*k*p**2*t*f/(1-p)
            assert exact <= bound
            scans += 1
    print("Exact tiny decoder and threshold comparisons", scans)


def propose():
    """Floating-point trial tangencies. Only the independent interval test certifies them."""
    mass = float(MEAN)
    p = mass/N
    cost = (1 << BITS)*K*p*p/(1-p)
    x = 0.6641632446705825
    y = exp(-x)*(1+x+cost*K*expm1(x)/x)
    past = total = tilted = 0
    points = []
    for t in range(K, 201):
        q = K/t
        delta = q-K/(t+1)

        def residual(z):
            return q*(1+z)+past+cost*t*expm1(z)/z-y*exp(z)

        if residual(mass) >= 0:
            break
        lo, hi = x, mass
        for _ in range(60):
            mid = (lo+hi)/2
            if residual(mid) > 0:
                lo = mid
            else:
                hi = mid
        x = (lo+hi)/2
        slope = q*x+past+cost*t*(expm1(x)-x)/x**2
        weight = delta*(1-total+tilted*exp(-x))/slope
        points.append((t, arb(x), arb(weight)))
        tilted += weight*exp(x)
        total += weight
        past += delta*x
        y -= delta*exp(-x)
    return points


def certify():
    """An upper tangent to the entire weighted sum, with interval arithmetic."""
    lam = arb(MEAN.numerator)/MEAN.denominator
    p = lam/N
    step = -(1-p).log()
    limit = N*step
    correction = K*lam*p/2
    c = p/((1-p)*step)
    cost = (1 << BITS)*K*p*step/(1-p)
    z = arb(488648)/1_000_000
    points = propose()
    last = points[-1][0]
    assert [t for t, _, _ in points] == list(range(K, last+1))
    assert cost*last < 3*z
    q = {t: arb(K)/t for t in range(K, last+2)}
    delta = {t: q[t]-q[t+1] for t, _, _ in points}
    gradient = {t: arb(0) for t, _, _ in points}
    value = arb(0)
    for t, x, weight in points:
        assert weight > 0 and 0 < x < limit
        past = arb(0)
        tail = q[last+1]*(x-limit).exp()
        for r, other, _ in points:
            if r < t:
                past += delta[r]*other
                gradient[r] += weight*c*delta[r]
            if r > t:
                term = delta[r]*(x-other).exp()
                tail += term
                gradient[r] += weight*term
        h = x.expm1()/x
        derivative = (x.exp()-h)/x
        value += weight*(c*(past+q[t]*x)+q[t+1]-tail+cost*t*h-z*x.exp())
        gradient[t] += weight*(c*q[t]-tail+cost*t*derivative-z*x.exp())
    # Every variable lies in [0, limit]. This maximum over the box also
    # bounds the smaller domain of nondecreasing cumulative masses.
    upper = value
    for t, x, _ in points:
        upper += gradient[t]*(limit/2-x)+abs(gradient[t])*limit/2
    assert upper < 0
    assert z+correction < arb(48865)/100000
    print("Threshold range, tangent upper, success upper",
          (K, last), upper.str(13), (z+correction).str(13))


def construct():
    p = arb(MEAN.numerator)/(MEAN.denominator*N)
    count = K*((1 << 19)-1)
    assert 2*count <= N
    single = count*p*(1-p)**(count-1)
    success = single*(1+(1-p)**count)
    assert success > arb(52062959)/100000000
    print("38 bits, labels per block, success lower", count, success.str(13))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    tiny()
    certify()
    construct()
    print("CPU seconds", round(process_time()-start, 4))
