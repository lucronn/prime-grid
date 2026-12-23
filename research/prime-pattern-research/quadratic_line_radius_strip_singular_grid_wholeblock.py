"""Ordinary parity and proof controls on entire signed color cells."""

from collections import Counter
from math import ceil, isqrt, log, prod

from flint import arb, ctx, fmpz

from quadratic_line_radius_strip_singular_grid_sparseproof import double, negative_trace, together
from structure import primes_through


K = 166_096_422
W = 2112
H = 2*K+3
LAG = 24
B = 1 << 45


def control(width, lag):
    stats = Counter()
    k = 3*width+7
    d = k-width
    center = 1 << (2*k+3)
    for b in (9, 27, 45, 63):
        w = 1+(b << (d-1))
        step = 9 << (k-lag-1)
        limit = isqrt(center-1)
        bins = {}
        for j in range(-((limit+w)//step), (limit-w)//step+1):
            coeff = b+(9*j << (width-lag))
            a = (1 << (2*width+5))-coeff*coeff
            x = w+j*step
            n = center-x*x
            assert x == 1+(coeff << (d-1)) and x % 36 == 1
            assert n == (a << (2*d-2))-(coeff << d)-1 and a > 0
            prime = bool(fmpz(n).is_prime())
            ordinary = prod(e+1 for _, e in fmpz(n).factor()) % 4 == 2
            assert not prime or ordinary
            for replay in (False, True):
                chain = negative_trace if replay else double
                value = chain(-4 if replay else 4, d-1, n)
                left, right = together(value, a, abs(coeff), n, replay)
                assert ((chain(left, d-2, n)+right) % n == 0) == prime
            bins[abs(x)] = j, ordinary
            stats["labels"] += 1
            stats["primes"] += prime
            stats["false"] += ordinary and not prime
            stats["negative"] += coeff < 0
        # Enumerate the positive odd roots independently, then check tags.
        base = 1 << (k-lag-1)
        direct = {x for s in (w % base, -w % base)
                  for x in range(s, limit+1, base) if x % 36 in (1, 35)}
        assert set(bins) == direct
        for depth in range(len(bins).bit_length()+1):
            groups = {}
            parity = {}
            for x, (j, bit) in bins.items():
                residue = x*x % (1 << (k-lag+depth))
                groups.setdefault(residue, set()).add(j % (1 << depth))
                parity[residue] = parity.get(residue, 0) ^ bit
            assert len(groups) == min(1 << depth, len(bins))
            assert all(len(values) == 1 for values in groups.values())
            assert sum(parity.values()) % 2 == sum(bit for _, bit in bins.values()) % 2
            stats["child bins"] += len(parity)
    print("Toy width, lag, stats", width, lag, dict(stats))
    return stats


def geometry():
    denominator = 1 << (LAG+1)
    radius = isqrt(8*denominator**2)//9
    length = 2*radius+1
    assert length == 21_090_281
    err = arb(2)**-60
    assert (9+18*(1 << 2040))*arb(2)**(-W-1)+arb(2)**(-K) < err
    end = arb(9*radius)/denominator
    assert end+err < arb(8).sqrt() < end+arb(9)/denominator-err
    low_ratio = 8-(end+err)**2
    lower = 2*K+low_ratio.log()/arb(2).log()
    old_upper = 2*K-40+(8-(end-err)**2).log()/arb(2).log()
    threshold = 99_999_999*arb(10).log()/arb(2).log()
    assert lower > threshold > old_upper
    assert 0 < 9+18*(1 << 2040) < 9 << (W-LAG)
    assert (9+18*(1 << 2040)+(9*radius << (W-LAG)))**2 < 1 << (2*W+5)
    assert K-W >= 2*W+7
    assert (9*(length-1))**2 < 1 << (2*LAG+7)
    print("Span, count, low ratio, binary digit surplus", radius, length, low_ratio,
          lower-threshold)
    print("Minimum-height endpoint, upper bound on binary surplus", old_upper-threshold)
    return length


def square_constant():
    limit = 65536
    ratio = arb(1)
    count = 0
    for p in primes_through(limit):
        if p % 8 not in (1, 7):
            continue
        ratio *= 1+arb(2)/((p-2)*(p+1))
        if p <= 97:
            for root in (x for x in range(p) if (x*x-8) % p == 0):
                roots = [x for x in range(root, p*p, p) if (8-x*x) % (p*p) == 0]
                assert len(roots) == 1
                assert sum(((8-(roots[0]+p*p*t)**2)//(p*p)) % p == 0
                           for t in range(p)) == 1
                count += 1
    upper = ratio*(arb(2)/(limit-2)).exp()
    print("Simple-root tests, false ratio interval", count, ratio-1, upper-1)


def accelerated_constant():
    limit = 1 << 17
    with ctx.workprec(128):
        ratio = arb.pi()**4/(64*arb(2).sqrt())
        for p in primes_through(limit):
            if p == 2:
                continue
            if p % 8 in (1, 7):
                ratio *= 1+arb(2*p-1)/(p**3*(p-2))
            else:
                ratio *= 1-arb(1)/p**4
        lower = ratio*(1-arb(1)/(3*limit**3))-1
        upper = ratio/(1-arb(1)/(limit*(limit-2)))-1
        print("Accelerated false ratio, lower and upper", lower, upper)
        assert arb(".06999124398180") < lower < upper < arb(".06999124404409")


def costs(length):
    lo = 3.6999/(H*log(2))
    hi = 3.7003/(99_999_999*log(10))
    first = .99*length*lo
    second = 1.01*hi**2*(length**2+length/.0665848**2)*(1+3e-12)
    odd = first-second
    depth = (length-1).bit_length()
    paths = [((H+7*W+13)*.0066899224+(H+19*W+38)*linear)/86400
             for linear in (0., .001)]
    print("First, second, odd, depth, proof days", first, second, odd, depth, paths)
    for blocks in (2, 3, 4, 5):
        calls = blocks-1+depth
        clean = 1-(1-odd)**blocks
        floor = clean-blocks*.03-.002
        sequential = clean*(odd-.03)/odd-.002
        tolerated = (clean-.502)/blocks
        days = [(290-2*p)/calls for p in paths]
        print("Blocks, calls, clean, net, sequential, union false cap, price",
              blocks, calls, clean, floor, sequential, tolerated, days)
    assert ceil(log(length, 2)) == depth


if __name__ == "__main__":
    a = control(9, 4)
    b = control(11, 5)
    assert a["false"]+b["false"] > 0
    square_constant()
    accelerated_constant()
    costs(geometry())
