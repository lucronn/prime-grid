"""Sine-transform witness against heat-time filters, and dyadic interpolation."""

from fractions import Fraction as Q
from math import erfc, exp, fsum, log, pi, prod, sin, sqrt
from time import process_time

from flint import arb, ctx


def heat(a, x):
    return exp(-pi*(a*x)**2)/(pi*x)+erfc(sqrt(pi)*x/a)


def signed():
    """Cancel the kernel at x=1/4 and x=1/2, keeping the total weight one."""
    p, q, r = (heat(a, 0.25) for a in (0.5, 1, 2))
    a, b, c = (heat(t, 0.5) for t in (0.5, 1, 2))
    det = (p-r)*(b-c)-(q-r)*(a-c)
    v = (c*(q-r)-r*(b-c))/det
    w = (r*(a-c)-c*(p-r))/det
    result = (v, w, 1-v-w)
    for x in (0.25, 0.5):
        assert abs(fsum(c*heat(a, x) for c, a in zip(result, (0.5, 1, 2)))) < 1e-10
    return result


def witness(u):
    D = 3*(1+58*4**u)
    T = sqrt(D)
    L, R = int(T/8), int(T/4)
    sine = [2*sin(2*pi*j/D)/T for j in range(D)]
    frequencies = range(1, R+1)

    def transform(v, j):
        return fsum(sine[j*k % D]*v[k] for k in frequencies)

    v = [float(k > L) for k in range(R+1)]
    for _ in range(24):
        v[1:L+1] = [-transform(v, j) for j in range(1, L+1)]
    assert max(abs(v[j]+transform(v, j)) for j in range(1, L+1)) < 1e-12
    stop = int(16*T)
    assert 2*stop < D
    psi = [(v[j] if j <= R else 0)+transform(v, j) for j in range(stop+1)]
    assert max(map(abs, psi)) < 1.4
    coefficients = signed()
    times = (0.5, 1, 2)
    raw = [[heat(a, j/T) for j in range(1, stop+1)] for a in times]
    combo = [fsum(c*w for c, w in zip(coefficients, row)) for row in zip(*raw)]
    results = []
    for weights in [*raw, combo]:
        score = fsum(p*y for p, y in zip(psi[1:], weights))/T
        absolute = fsum(map(abs, weights[L:]))/T
        results.append(score)
        assert absolute > 0.05
        print("Witness and absolute tail divided by T", round(score, 10), round(absolute, 10))
    assert max(results)-min(results) < 1e-10
    print("u, D, cutoff, coefficients", u, D, L, coefficients)


def bounds():
    p = arb.pi()
    assert 4/p-1/4+arb(1)/2 > arb(3)/2
    assert (arb(9).log()+1)/p+(-p).exp()/(2*p*p) < arb("1.05")
    z = p*arb("0.99")**2
    assert (-z).exp()/(z*p) < arb("0.005")
    assert arb(64)/(3*p)+5*arb(2).sqrt()/4 < 9
    for m in (1, 2, 5, 16, 64):
        nodes = list(range(1-m, m+1))
        for residue in range(1, 6):
            t = Q(residue, 6)
            weights = [prod((t-j)/(k-j) for j in nodes if j != k) for k in nodes]
            assert sum(weights) == 1
            assert all(abs(w)*abs(t-k) <= min(t, 1-t) for w, k in zip(weights, nodes))
            assert sum(map(abs, weights)) < 2*(1+log(m))
    print("Interpolation stencils checked", 25)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    bounds()
    witness(4)
    witness(5)
    print("Internal CPU", round(process_time()-start, 6))
