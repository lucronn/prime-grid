"""Explicit Mertens bounds for the determinant-58 ring-class screens."""

from math import isqrt
from time import process_time

from flint import arb, ctx, fmpz

from proth_diffusion_fareybalance import M, ball, charge
from proth_cm58genus import B, N


def phases(f):
    result = [0]
    for _ in range(f-1):
        t = result[-1]
        result.append((t+1)*pow(1-58*t, -1, f) % f)
    assert len(set(result)) == f and (result[-1]+1) % f == 0
    return result


def finite_parts(f):
    """Poisson sum over c, then sum the exponentially small b corrections."""
    pi = arb.pi()
    amp = pi/(f*arb(58).sqrt())
    cosines = [(2*pi*j/f).cos() for j in range(f)]
    bound = f*56
    out = []
    for g in (1, 29):
        drift = amp*arb(29).log()/4 if g == 1 else arb(0)
        sums = [drift for _ in range(f)]
        rate = amp*2*g
        for b in range(1, bound, 2):
            rho = (-rate*b).exp()
            for t in range(f):
                x = rho*cosines[g*b*t % f]
                sums[t] += amp/b*(2*x-2*rho*rho)/(1-2*x+rho*rho)
        tail = 4*amp*(-rate*bound).exp()/(1-(-rate).exp())
        assert tail < arb("1e-17")
        out.append([sums[t]+arb(0, "1e-17") for t in phases(f)])
    return out, cosines


def mertens(f):
    sums, cosines = finite_parts(f)
    pole = arb.pi()/arb(232).sqrt()
    logs = pole.log()
    low = arb(99)
    for sign in (1, -1):
        for k in range(f):
            if sign == 1 and k == 0:
                continue
            value = sum((sums[0][j]+sign*sums[1][j])*cosines[k*j % f] for j in range(f))
            assert value > arb("0.75")
            low = min(low, value)
            logs += value.log()
    return arb.const_euler()/(2*f)+logs/(2*f), low


def first_powers(f):
    """Lower bound for the log Euler terms already charged below B."""
    start = sum(arb(1)/p**2 for p in (3, 5, 7, 11, 13, 17, 19, 23))
    count = 0
    for y in range(f, isqrt(B//58)+1, f):
        row = 58*y*y
        for x in range(1, isqrt(B-row)+1, 2):
            p = row+x*x
            if fmpz(p).is_prime():
                count += 1
                start += arb(2)/p
    return start, count


def estimates(k):
    f = 1 << k
    constant, low = mertens(f)
    prefix, count = first_powers(f)
    length = M*arb(2).log()
    y = length/2
    error = max(1210, 1000*f)
    nu = y.log()/(2*f)+constant+2*error/y-prefix+arb(2)/(B-1)
    moment = (y/(2*f)+error)/length*B/(B-1)
    radius = arb(B).sqrt()
    width = f*arb(58).sqrt()
    integral = arb.pi()/(8*width*(radius-1-width)**2)
    repeated = (2*(1 << 26)*integral*(1+1/radius)**4)*B/(B-1)
    return low, constant, prefix, count, nu, moment, repeated


def plan(k):
    low, constant, prefix, count, nu, moment, repeated = estimates(k)
    ratio = nu.exp()*(1+(nu+2)*moment)-1
    print("k, min L, Mertens constant, prefix and prime count",
          k, low.str(8), constant.str(11), prefix.str(11), count)
    print("Mass, moment, reference, repeated", nu.str(11), moment.str(11),
          ratio.str(11), repeated.str(9))
    for r in range(1, 13):
        beta = ball(charge(r))
        floors = []
        for lam in (arb(3)/2, arb(20)/11, arb(11)/5):
            second = 11*lam*lam/10
            raw = max((4*lam-second)/6, (6*lam-second)/12)
            floors.append(raw-beta*(lam*ratio+repeated))
        lower = min(floors)
        if lower > arb(1)/2:
            allowance = (arb(7)/120/beta-2*repeated/3)/ratio
            print("Tries, percent, ratio allowance, seconds per label", r,
                  (100*lower).str(10), allowance.str(9),
                  round((31536000-(r+1)*2300000-1000)/N, 6))
            return
    print("Insufficient lower bound at twelve attempts", (100*lower).str(10))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 144
    start = process_time()
    for k in (2, 3, 4, 5, 6):
        plan(k)
    print("CPU", process_time()-start)
