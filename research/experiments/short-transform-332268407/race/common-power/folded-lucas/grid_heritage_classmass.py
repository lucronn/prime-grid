"""Interval bounds on the identity-class prime harmonic mass for the 127 grid."""
from argparse import ArgumentParser
from functools import cache
from math import gcd, isqrt, lcm
from time import process_time

from flint import arb, ctx, fmpz
from grid_strip_holdout import small_primes

M = 466_410_537
MIN_BITS = 332_192_806
YBITS = 233_205_269
P = 127


def reduce_form(a, b, c):
    """Reduce in the proper equivalence class, ignoring boundary tie conventions."""
    while True:
        q = (a-b)//(2*a)
        b, c = b+2*a*q, c+b*q+a*q*q
        if a <= c:
            assert abs(b) <= a
            return a, b, c
        a, b, c = c, -b, a


def unit_logs(f):
    """The odd units modulo 2f have coordinates (-1)^e 5^k."""
    c = 2*f
    signs = min(2, f)
    table = {(-1)**e*pow(5, k, c) % c: (e, k)
             for e in range(signs) for k in range(f//signs)}
    assert len(table) == f
    return table


def classes(f):
    c = 2*f
    assert 128 % c == 0 and 74**2+P*35**2 == 11**5
    # The chosen prime over 11 has sqrt(-127) = -4 mod 11.
    assert (74-4*35) % 11 == 0 and 74 % 11
    ratio = (74+35)*pow(74-35, -1, c) % c
    logs = unit_logs(f)
    for j in range(-2, 3):
        g = 11**abs(j)
        root = (0, 4, 92)[abs(j)] * (-1 if j < 0 else 1)
        assert (root**2+P) % g == 0
        for t in range(1, c, 2):
            # Generator a+b+b*sqrt(-127), a odd and b=d*a+f*g*v.
            d = (t-1)//2
            if g > 1:
                d += f*((-pow(1+root, -1, g)-d)*pow(f, -1, g) % g)
            assert (1+(1+root)*d) % g == 0
            a0, rem = divmod(1+2*d+128*d*d, g)
            assert not rem and a0 % 2
            b0 = (2+256*d)*f
            c0 = 128*f*f*g
            # (74+35*w) generates the fifth power of the conjugate of our prime.
            e, k = logs[pow(t, 5, c)*pow(ratio, j, c) % c]
            yield (j, e, k), reduce_form(a0, b0, c0), reduce_form(2*a0, b0, c0//2)


def finite_part(f, form):
    """Varying part of the Epstein zeta constant at one, up to sign of the vector."""
    a, b, c = form
    assert 4*a*c-b*b == 4*P*f*f
    pi = arb.pi()
    delta = arb(P).sqrt()*f
    z = (-2*pi*delta/a).exp()
    assert z < arb("0.005")
    result = pi**2/(6*a)+pi*arb(a).log()/(2*delta)
    for n in range(1, 12):
        rho = z**n
        x = rho*(pi*n*b/a).cos()
        result += pi/(delta*n)*(2*x-2*rho**2)/(1-2*x+rho**2)
    assert 4*pi/delta*z**12/(1-z) < arb("1e-26")
    return result + arb(0, "1e-26")


@cache
def genus_check(a, b):
    """Compute each nontrivial quadratic character independently over Q."""
    modulus = 8 if b else 4

    def dirichlet(twist):
        period = modulus * (P if twist else 1)
        total = arb(0)
        for n in range(1, period, 2):
            sign = (-1)**(a*((n-1)//2) + b*((n*n-1)//8))
            if twist:
                residue = pow(n, (P-1)//2, P)
                sign *= -1 if residue == P-1 else residue
            total -= sign*(arb(n)/period).digamma()
        return total/period

    return dirichlet(False)*dirichlet(True)


def constants(f):
    data = [(key, finite_part(f, a)-finite_part(f, b)/2) for key,a,b in classes(f)]
    pole = 5*arb.pi()/(4*arb(P).sqrt())
    logs = pole.log()
    minimum = arb(10)
    signs = min(f, 2)
    m = f//signs
    length = lcm(5, signs, m)
    cs = [(2*arb.pi()*k/length).cos() for k in range(length)]
    for i in range(5):
        for a in range(signs):
            for b in range(m):
                if (i,a,b) == (0,0,0):
                    continue
                value = sum(s*cs[(i*j*(length//5)+a*e*(length//signs)+b*k*(length//m)) % length]
                            for (j,e,k),s in data)
                assert value > arb("0.15")
                if i == 0 and 2*b % m == 0:
                    assert value.overlaps(genus_check(a, int(b != 0)))
                minimum = min(minimum, value)
                logs += value.log()
    return (arb.const_euler()+logs)/(5*f), minimum


def prime_classes(bound):
    """Identify every odd split prime up to B via reduced forms at f=16."""
    primes = [p for p in small_primes(bound) if p > 2]
    split = {p: [] for p in primes if pow(-P, (p-1)//2, p) == 1}
    f = 16
    for key, (a,b,c), _ in classes(f):
        # Enumerate a*x^2 + b*x*y + c*y^2 up to an overall sign.
        for y in range(isqrt(a*bound//(P*f*f))+1):
            radius = isqrt(4*a*bound-4*P*f*f*y*y)
            low = -((radius+b*y)//(2*a))
            if y == 0:
                low = 1
            for x in range(low, (radius-b*y)//(2*a)+1):
                p = a*x*x+b*x*y+c*y*y
                if p in split:
                    split[p].append(key)
    for (j,e,k),(j1,e1,k1) in split.values():
        assert j+j1 == 0 and e == e1 and (k+k1) % 8 == 0
    return primes, split


def prefix(f, primes, split, bound):
    correction = arb(0)
    permitted = set()
    signs = min(f, 2)
    m = f//signs
    for p in primes:
        if p in split:
            j,e,k = split[p][0]
            order = lcm(1 if j == 0 else 5, signs//gcd(signs,e), m//gcd(m,k))
            if order == 1:
                permitted.add(p)
            correction -= 2*(1-arb(1)/p**order).log()/order
        elif p == P:
            correction -= (1-arb(1)/p**signs).log()/signs
        else:
            correction -= (1-arb(1)/(p*p)).log()
    actual = set()
    for y in range(f, isqrt(bound//P)+1, f):
        for x in range(1, isqrt(bound-P*y*y)+1):
            q = x*x+P*y*y
            if q in split:
                actual.add(q)
    assert actual == permitted
    return correction, len(permitted)


def estimates(f, primes, split, bound):
    constant, low = constants(f)
    correction, count = prefix(f, primes, split, bound)
    E = max(810, int((43*18*f/low).upper().ceil().unique_fmpz())+1)
    t = YBITS*arb(2).log()
    size = M*arb(2).log()
    main = t.log()/(5*f)+constant-correction
    # Tail at p>B of higher powers and endpoint conversion.
    radius = 2*E/t + arb(2)/bound + arb("1e-25")
    mass = main + arb(0, radius.upper())
    moment = (t/(5*f)+arb(0, E+50))/size
    ratio = mass.exp()*(1+(mass+2)*moment)-1
    uniform = arb(1)/(10*f)+(E+50)/(MIN_BITS*arb(2).log())
    worst = mass.exp()*(1+(mass+2)*uniform)-1
    print("f, min L, constant, correction, prime count, E",
          f,low.str(8),constant.str(11),correction.str(12),count,E)
    print("Mass range, upper weighted moment, upper reference ratio",
          mass.lower().str(12), mass.upper().str(12), moment.upper().str(12),
          ratio.upper().str(12))
    print("Uniform upper moment and reference ratio", uniform.upper().str(12),
          worst.upper().str(12))
    return mass, moment


def repeated(bound):
    """Upper bounds for sum 2/(p*(p-1)) over all permitted primes above bound."""
    limit = 1 << 26
    totals = {f: 0 for f in (1, 2, 4, 8, 16)}
    for y in range(1, isqrt(limit//P)+1):
        base = P*y*y
        row = 0
        for x in range(1+y%2, isqrt(limit-base)+1, 2):
            p = x*x+base
            if p > bound and fmpz(p).is_prime():
                row += (1 << 100)//(p*(p-1))+1
        for f in totals:
            if y % f == 0:
                totals[f] += row
    h = arb(limit).sqrt()
    out = {}
    for f, total in totals.items():
        d = f*arb(P).sqrt()
        tail = arb.pi()*(1+1/h)**4/(8*d*(h-1-d)**2)*limit/(limit-1)
        out[f] = 2*(arb(total)/2**100+tail)
        print("f, upper square charge", f, out[f].upper().str(12))
    return out


def replay(bits=22):
    assert bits in (20, 22)
    bound = 1 << bits
    discrepancy = sum(((arb(128*g)/127).sqrt()+1)/2+2/arb(128*g).sqrt()
                      for g in (1, 11, 11, 121, 121))
    assert discrepancy < 18
    assert 1+14*18/(5*arb.pi()/(4*arb(P).sqrt())) < 810
    primes, split = prime_classes(bound)
    squares = repeated(bound)
    out = {}
    for f in squares:
        mass, moment = estimates(f, primes, split, bound)
        out[f] = mass, moment, squares[f]
    return out


if __name__ == "__main__":
    args = ArgumentParser(description=__doc__)
    args.add_argument("--bits", type=int, choices=(20, 22), default=22)
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    replay(args.parse_args().bits)
    print("CPU",process_time()-start)
