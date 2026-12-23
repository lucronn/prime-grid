"""Finite harmonic bounds for principal split primes at discriminant −76831."""
from math import isqrt
from time import process_time

from flint import arb, ctx, fmpz

from grid_heritage_classmask import D, H, powers_of_two
from grid_heritage_257pool import SIZE, TRIAL
from grid_strip_holdout import small_primes


def finite(form):
    a, b, c = form
    assert 4*a*c-b*b == D and abs(b) <= a <= c
    pi = arb.pi()
    delta = arb(D).sqrt()/2
    z = (-2*pi*delta/a).exp()
    assert z < arb("0.005")
    constant = pi*pi/(6*a)+pi*arb(a).log()/(2*delta)
    for j in range(1, 12):
        r = z**j
        term = r*(pi*b*j/a).cos()
        constant += pi/(delta*j)*(2*term-2*r*r)/(1-2*term+r*r)
    assert 4*pi/delta*z**12/(1-z) < arb("1e-26")
    return constant+arb(0, "1e-26")


def class_constants():
    forms = powers_of_two()
    pole = H*arb.pi()/arb(D).sqrt()
    discrepancy = sum(1+2*(arb(a)/D).sqrt()+1/arb(a).sqrt() for a, _, _ in forms)
    values = [None]*H
    for form, index in forms.items():
        values[index] = finite(form)
    cosines = [(2*arb.pi()*i/H).cos() for i in range(H)]
    terms = []
    for k in range(1, H):
        value = sum(x*cosines[k*j % H] for j, x in enumerate(values))
        assert value > 0
        terms.append(value)
    assert all(a.overlaps(b) for a,b in zip(terms, reversed(terms)))
    constant = (arb.const_euler()+pole.log()+sum(x.log() for x in terms))/H
    # Average each character's error bound before using partial summation.
    bound = (1+14*discrepancy/pole+43*discrepancy*sum(1/v for v in terms))/H
    print("Discrepancy, min L, constant, averaged error",
          *(x.str(14) for x in (discrepancy, min(terms), constant, bound)))
    return constant, bound


def principal_primes(limit):
    """At odd unramified primes a principal generator has integral coordinates."""
    for y in range(1, isqrt(limit//D)+1):
        base = D*y*y
        for x in range(1+y%2, isqrt(limit-base)+1, 2):
            q = base+x*x
            if fmpz(q).is_prime():
                yield q


def charges():
    # A lower Euler prefix suffices, so omit the order-257 terms of nonprincipal primes.
    prefix = -(1-arb(1)/D).log()
    for p in small_primes(1 << 16):
        if p > 2 and pow(-D, (p-1)//2, p) == p-1:
            prefix -= (1-arb(1)/(p*p)).log()
    limit = 1 << 28
    small = total = 0
    for q in principal_primes(limit):
        if q <= TRIAL:
            small += 1
            prefix -= 2*(1-arb(1)/q).log()
        else:
            total += (1 << 100)//(q*(q-1))+1
    radius = arb(limit).sqrt()
    d = arb(D).sqrt()
    tail = arb.pi()*(1+1/radius)**4/(8*d*(radius-1-d)**2)*limit/(limit-1)
    repeats = 2*SIZE*(arb(total)/(1 << 100)+tail)
    print("Small principal count, lower prefix, repeat charge",
          small, prefix.str(14), repeats.str(14))
    return prefix, repeats


def bounds():
    constant, error = class_constants()
    prefix, repeats = charges()
    t = 166_096_435*arb(2).log()
    mass = t.log()/H+constant-prefix+2*error/t+arb(2)/TRIAL+arb("1e-25")
    moment = arb(1)/(2*H)+(error+1)/(332_192_810*arb(2).log())
    ratio = mass.exp()*(1+(mass+2)*moment)-1
    print("Upper harmonic weight, log moment, cofactor ratio, repeats",
          *(x.upper().str(14) for x in (mass, moment, ratio, repeats)))
    assert mass < arb("0.061884") and moment < arb("0.002016")
    assert ratio < arb("0.06826") and repeats < arb("0.013207")
    false = arb("1.20002")*arb("0.06826")+arb("0.013207")
    success = arb("0.69881")-false
    print("Conditional false mean cap and selection floor", false.str(11), success.str(11))
    assert success > arb("0.60368")
    return ratio, repeats


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    bounds()
    print("CPU seconds", process_time()-start)
