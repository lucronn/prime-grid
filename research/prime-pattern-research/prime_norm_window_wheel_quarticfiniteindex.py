"""Recheck the finite adaptive-wheel ceiling with downward integer arithmetic."""

from collections import Counter
from math import exp, fsum, gcd, lcm, log, log2, pi, prod, sqrt

from prime_norm_window_wheel_quarticindex import complete_hits, order, primes_to, sign
from prime_norm_window_wheel_quarticsparseindex import distribution, divisors


SCALE = 10**24


def series(a, b):
    # The first 16 terms of 2 atanh((a-b)/(a+b)), floored separately.
    assert b <= a <= 2*b
    p, q = a-b, a+b
    x, y = p, q
    lower = 0
    for k in range(1, 32, 2):
        lower += (2*SCALE*x)//(k*y)
        x *= p*p
        y *= q*q
    return lower


def lower_log(a, b, log_two):
    k = 0
    while 2*b <= a:
        k += 1
        b *= 2
    return k*log_two+series(a, b)


def finite_sum():
    primes = primes_to(48611)
    assert len(primes) == 5000 and prod(primes[:4900]).bit_length() == 68120
    assert len(primes_to(211)) == 47 and 211 > 75*exp(1)
    odd = primes[1:]
    constant = SCALE*prod(p-2 for p in odd)//prod(p-1 for p in odd)
    log_two = series(2, 1)
    total = 0
    for m in range(2, 13000, 2):
        n = m
        while n%2 == 0:
            n //= 2
        c = constant
        for p in odd:
            if p*p > n:
                break
            if n%p == 0:
                c = c*(p-1)//(p-2)
                while n%p == 0:
                    n //= p
        if n > 1:
            c = c*(n-1)//(n-2)
        total += c*lower_log(13000, max(m, 75), log_two)//m
    assert total*10000 > 16749*SCALE**2

    # Floating reference without factoring any m.
    table = [1.]*13000
    c = 1.
    for p in odd:
        c *= (p-2)/(p-1)
        for m in range(p, 13000, p):
            table[m] *= (p-1)/(p-2)
    direct = c*fsum(table[m]*log(13000/max(m, 75))/m for m in range(2, 13000, 2))
    assert abs(direct-total/SCALE**2) < 1e-12
    print("constant, scaled floor / 10^20, float", constant/SCALE, total//10**28, direct)


def parameters():
    low, high, k = 375000, 115000000, 5000
    power = 65536+len(primes_to(101))*log2(24000*101)
    assert power < 66100 and 66100*log(2) < 45818 < low/8
    assert log(2)*10+log(13000**2)+log(2)+2*(log(13000**3*10**15)+45818) < low
    assert (1.00001/(2*pi)+2/low)+1.00001**2/(8*pi)+2/low**2+1.00001/low < .21
    assert .21*(1+exp(.05)) < 1
    assert log(10*(1+10**15)*13000**3*(4*13000**2+1)*low)+45818-low/2 < -100000
    medium = 1e-20+52000/1e15*log(high/low)+36/k*40/(low-.1)**.25+4/k*20/sqrt(low-.1)
    shell = 8*.106*6.01/.374
    assert .1055 > exp(.1)-1 and .5-(45818+.75*log(low)-log(.1055))/low > .374
    assert 3/(.5-2.25*log(low)/low) < 6.01-1e-4
    assert medium < .012 and shell < 13.63
    assert 136.3*low/(low-.1) < 140
    assert 140*(log(high)+1)/k < .548 < .564 < .99*(log(115/65)-log(1+.1/low))
    assert .99*1.6749-.012 > 1.645
    b = 2**17
    assert 1/(8*pi)+2/log(b)**2+1/log(b) < .15
    assert .15*(4*log(b)+6)/sqrt(b)+1/b < .023
    cap = 117_000_000/log(b)*exp(.023-1.645)
    assert cap < 1962000
    print("medium, shell, final ratio, independent three-slot cap", medium, shell,
          cap, 1-(1-1962000*9.115e-8)**3)


def proxy():
    stats = Counter()
    first = None
    for p in primes_to(1103)[1:]:
        index = (p-1)//order(p)
        # The first range had no eligible index with an omitted prime.
        if p > 499 and gcd(32*27*25, p-1)%index == 0:
            continue
        for wheel in (1, 4, 7, 18, 30, 49):
            d = gcd(lcm(wheel, 32*27*25), p-1)
            if d > 20:
                continue
            small = d
            for ell in (2, 3, 5):
                while small%ell == 0:
                    small //= ell
            smooth = d//small
            i = gcd(index, smooth)
            # Evaluate each truncated divisor sum, including non-squarefree terms.
            for candidate in divisors(smooth):
                indicator = 0
                for j in divisors(smooth//candidate):
                    if index%(candidate*j) or any(j%(ell*ell) == 0 for ell in (2, 3, 5)):
                        continue
                    indicator += (-1)**sum(j%ell == 0 for ell in (2, 3, 5))
                assert indicator == (candidate == i)
            step = gcd(wheel, d)
            kernel = gcd(step*i, p-1)
            assert d%kernel == 0
            for v in (-238, -47, 1, 14, 239):
                for b in {0, wheel-1}:
                    start = pow(-2, b%step, p)
                    values = (start*pow(z, step*i, p)%p for z in range(1, p))
                    count = sum((x**4+sign(v)*x**3+v*x*x+1)%p == 0 for x in values)
                    assert count <= 4*d
                    hits, length = complete_hits(p, wheel, b, v)
                    truth = hits*(p-1)//length
                    if i == index:
                        assert count == truth
                        stats["exact"] += 1
                    elif truth != count:
                        stats["omitted error"] += 1
                        if first is None:
                            first = p, wheel, v, b, index, i, count, truth
    assert first
    print("proxy cases, first mismatch", dict(stats), first)


def clipped():
    def loss(p):
        # For each tested p>70, the third power exceeds 13,000.
        a = log(13000/75)
        f1 = max(0, log(13000/max(p, 75)))
        f2 = max(0, log(13000/max(p*p, 75)))
        return (a-f1)/(p-1)+(f1-f2)/(p*(p-1))+f2/(p*p*(p-1))

    for wheel in (24, 72, 210, 420, 2310):
        counts = Counter(gcd(wheel, r-1) for r in range(wheel) if gcd(wheel, r) == 1)
        law = distribution(wheel)
        assert all(counts[d] == sum(counts.values())*w for d, w in law.items())
    assert loss(223) > loss(227)
    assert loss(73) < loss(79)
    print("losses at 73, 79, 223, 227", [loss(p) for p in (73, 79, 223, 227)])


if __name__ == "__main__":
    parameters()
    finite_sum()
    proxy()
    clipped()
