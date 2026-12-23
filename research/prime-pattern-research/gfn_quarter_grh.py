"""Conditional compatible-mass floors at 83 bits and a quarter of the next band."""

from decimal import Decimal as D

from flint import arb, ctx, fmpz
from gmpy2 import jacobi

from gfn_sign_tail import projection


def checks():
    """Check the ordinary and signed projections, including nonunits and prime powers."""
    projection()
    tests = primes = 0
    for bits in range(3, 9):
        a = 1 << bits
        # Numbers of characters with each primitive conductor, starting at 1.
        counts = [1, 0]+[1 << (i-2) for i in range(2, bits+1)]
        assert sum(counts) == a//2
        assert sum(i*m for i, m in enumerate(counts)) == (bits-1)*a//2
        for d in (1, 3, 5, 7, 15, 35):
            for n in range(1, 2*a*d+1):
                ordinary = int(n % a == 1)
                signed = ((n % (2*a) == 1)-(n % (2*a) == a+1))*int(jacobi(n, d))
                scaled = 1 if n % 2 == 0 else a*(ordinary+signed)//2
                assert 0 <= scaled <= a
                tests += 1
                if ordinary and n > d and fmpz(n).is_prime():
                    expected = int(jacobi(2*d, n)) == (-1)**(n//a)
                    assert scaled == a*expected
                    primes += 1
    print("Projection checks and eligible primes", tests, primes)


def kernel_bound(h, a, mean_log_conductor):
    """Bound the averaged zero contribution for a parity-balanced projection."""
    two = arb(2)
    delta = arb(7)/100
    height = 14/h
    z = (delta**2+arb(1)/4).sqrt()
    s = z+arb(1)/2
    pole = (1/s+1/(s-1))/a
    constant = (mean_log_conductor-arb.pi().log())/2
    low = 2*z*(2*delta).atan()*(constant+(s/2).log()/2+pole)
    u = (2*delta).asinh()
    w = (2*height).asinh()
    high = (constant-3*two.log()/2+pole)*(w-u)+(w**2-u**2)/4+(-u).exp()
    return (low+high)/arb(7).atan()


def kernel(h, a):
    result = kernel_bound(h, a, 42*arb(2).log())
    assert result < arb("133.981428")
    print("Kernel ceiling", result.str(18))
    return result


def floors():
    a = 1 << 24
    x = arb(2)**79
    h = arb(36)/100_000
    allowance = arb(72)/10**6
    coefficient = kernel(h, a)
    rates = []
    for y in (arb(2)**83, 5*arb(2)**81):
        z = y*(-h).exp()
        assert x*h.exp() < z
        terms = {
            "nontrivial": a*coefficient*sum(1/(t.sqrt()*t.log()) for t in (x, z)),
            "trivial": a*sum(1/(t*t.log()*(1-t**-2)) for t in (x, z)),
            "ramps": h*(1/x.log()+1/z.log())/2,
            "squares": 2*a/x+2/x.sqrt(),
            "higher": 3*a/x.root(3)**2,
            "even": 2/x,
        }
        loss = sum(terms.values())
        assert loss < allowance
        removal = 1-allowance.exp()*x.log()/y.log()
        ticks = (removal*10**12).floor().unique_fmpz()
        assert ticks is not None
        rates.append(D(int(ticks))/10**12)
        print("GRH only", {name: value.str(13) for name, value in terms.items()})
        print("Upper bits, loss bound, removal floor",
              (y.log()/arb(2).log()).str(14), loss.str(18), rates[-1])
    return tuple(rates)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable projection and error checks")
    with ctx.workprec(192):
        checks()
        assert floors() == (D(".048124238496"), D(".051801968446"))
