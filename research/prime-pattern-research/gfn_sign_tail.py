"""Outward constants and finite controls for the GFN quadratic-sign tail."""

from math import gcd

from flint import arb, ctx
from gmpy2 import jacobi


def projection():
    """Sum the roots of unity exactly using x^(n/2) = -1 for primitive n-th x."""
    units = checks = 0
    for bits in range(3, 9):
        a = 1 << bits
        order = a // 2
        assert pow(5, order // 2, 2*a) == a+1
        seen = set()
        for sign in (1, -1):
            for j in range(order):
                residue = sign*pow(5, j, 2*a) % (2*a)
                seen.add(residue)
                counts = [0]*(order//2)
                for frequency in range(1, order, 2):
                    power = j*frequency % order
                    counts[power % (order//2)] += (1+sign)*(1 if power < order//2 else -1)
                assert not any(counts[1:])
                expected = (residue == 1)-(residue == 1+a)
                assert counts[0] == order*expected
                units += 1
                for d in (1, 3, 5, 7, 15, 35):
                    for t in range(d):
                        n = residue+2*a*t
                        symbol = int(jacobi(n, d))
                        assert bool(symbol) == (gcd(n, d) == 1)
                        target = 0
                        if n % a == 1:
                            target = (-1)**(n//a)*int(jacobi(d, n))
                        assert counts[0]*symbol == order*target
                        checks += 1
        assert len(seen) == a
    print("Unit projections and twisted residue checks", units, checks)


def constants():
    ctx.prec = 160
    two = arb(2)
    log2 = two.log()
    h = arb(1)/10**6
    height = 40_000_000
    a = 1 << 24
    k = 1 << 55
    x = two**79
    # Use a much smaller endpoint than the real upper cutoff.
    y = two**256
    for j in [*range(2, 50), k, k+1, 2*k]:
        for sign in (-1, 1):
            correction = (1-arb(sign)/(2*j-1)).log()+arb(sign*a)/(2*(a*j+1))
            assert abs(correction) < two/(j*j)
    # Sum from n=2, bounding terms after n=2 by the integral from 2.
    log_derivative = log2/4+(1+log2)/2
    assert log_derivative < arb("1.2")
    conductor = (57*log2-arb.pi().log())/2
    assert conductor+(arb(3)/2).log()/2+log_derivative < 22
    assert conductor+log_derivative < 22
    low = 3*22*(2*two.sqrt()).atan()
    log_t = arb(height).log()
    high = (22+log2/2)*log_t+log_t**2/4
    integral = (low+high)/(h*height/2).atan()
    assert integral < 361
    print("Kernel sum bound", integral)

    def nontrivial(z):
        return a*integral/(2*z.sqrt()*z.log())

    def trivial(z):
        return a/(2*z*z.log()*(1-z**-2))

    terms = {
        "low zeros": nontrivial(x),
        "low trivial": trivial(x),
        "both high": nontrivial(y)+trivial(y),
        "ramps": h.exp()-1+a/x,
        "squares": a/x+1/x.sqrt(),
        "higher powers": 3*a/(2*x.root(3)**2),
        "log correction": two/(k-1),
    }
    for name, value in terms.items():
        print(name, value.str(16))
    total = sum(terms.values())
    assert total < arb(".000072133")
    uplift = total.exp()
    optimistic = arb("1.781072417990198")*79/332_192_807
    print("Absolute log bound, multiplier and union for 15",
          total.str(16), uplift.str(16), (15*optimistic*uplift).str(16))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    projection()
    constants()
