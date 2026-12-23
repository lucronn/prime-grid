"""GRH occupancy, independent factorial-moment tails and capped output pricing."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import factorial, gcd, isqrt, prod

from flint import arb, ctx


ctx.prec = 180
R = 166096404
Q = 105250000
S = 221461820
P_LO = arb(14288242377)/10**17
P_HI = arb(14288242912)/10**17
OCC = arb(426523282)/10**12
LOG2 = arb(2).log()
B_HIGH = P_HI*(2*R+1)*LOG2/3


def physical():
    height = (2*R+1)*LOG2
    logx = 2*R*LOG2
    mean_low = arb(".9999920221175")-arb(2)**-410
    mean_high = arb(".9999920221636")+arb(2)**-410
    low = 2*(P_LO*height*mean_low/(arb.pi()*(logx+34))).sqrt()-arb(2)**-90
    high = 2*(P_HI*height*mean_high*(arb(1)/Q).exp()/(arb.pi()*logx)).sqrt()+arb(2)**-90
    assert arb(".00042652323") < low < high < OCC
    assert 2*R*33+64*(6046252+230-S) < -44000000*64
    assert 18*2**23 < 2**28 and 18 > 2**4
    assert arb(Q).log()-1+(1+arb(Q).log()+arb(6).log()+151846106*LOG2)/Q < arb("18.5")
    assert arb(Q)**arb("-.01")-arb(1)/5 > arb(".63")
    assert arb(3).log()/arb(3)**arb(".99") < arb(".38")
    assert arb(".38")/(arb.pi()/arb(8).sqrt()-arb(".0038")) < arb(".35")
    assert (LOG2/(arb(2)**arb(".99")-1)
            +2*arb(3).log()/(arb(3)**arb(".99")-1)) < 2
    assert 4*(arb(Q).log()+2)/(arb(".98")*arb(Q)**arb(".98")) < arb(".001")
    assert F(1850, 63)+F(11, 20)+1+F(35, 200)+1 < 34
    print("occupancy endpoints", low, high)
    print("two returns", 2*OCC-(1-arb(1)/10**6)*P_LO)


def chi(n):
    return (0, 1, 0, 1, 0, -1, 0, -1)[n % 8]


def local_controls():
    # F_p squared is the product of the two degree-one local L factors,
    # multiplied by the extra even-exponent series at an inert prime.
    changes = 0
    for sign, removed in product((1, -1), (False, True)):
        support = [int((sign == 1 or j % 2 == 0) and (not removed or j == 0))
                   for j in range(17)]
        for j in range(17):
            lhs = sum(support[k]*support[j-k] for k in range(j+1))
            uncorrected = sum(sign**k for k in range(j+1))
            if removed:
                rhs = int(j == 0)
            elif sign == 1:
                rhs = uncorrected
            else:
                rhs = sum(sum(sign**k for k in range(j-2*d+1)) for d in range(j//2+1))
                changes += lhs != uncorrected
            assert lhs == rhs
    assert changes
    # All complete groups here are elementary abelian, so the twists are real.
    for modulus in (8, 24):
        units = [j for j in range(modulus) if gcd(j, modulus) == 1]
        chars = [dict(zip(units, data)) for data in product((1, -1), repeat=len(units))]
        chars = [row for row in chars if all(row[i*j % modulus] == row[i]*row[j]
                                             for i, j in product(units, repeat=2))]
        assert len(chars) == len(units)
        coeff = {a: F(1, a)+sum(F(1, k*modulus+a)-F(1, k*modulus)
                                 for k in range(1, 6)) for a in units}
        norms = [sum(row[a]*coeff[a] for a in units)**2 for row in chars]
        assert sum(norms) == len(units)*sum(value**2 for value in coeff.values())
        assert sum(all(row[a] == 1 for a in units if chi(a) == 1) for row in chars) == 2
    end = 2**16
    sites = Counter()
    for x, z in product(range(-25, 26), repeat=2):
        value = 9*(4*x+1)**2+8*(9*z-1)**2
        if value < end:
            sites[value] += 1
    stats = Counter()
    for label in range(17, end, 72):
        rho = sum(chi(d)+chi(label//d) for d in range(1, isqrt(label)+1) if label % d == 0)
        assert isqrt(label)**2 != label
        assert 2*sites[label] == rho
        prime = all(label % p for p in range(2, isqrt(label)+1))
        assert not prime or sites[label] == 1
        assert min(2, sites[label]) <= 2*(rho > 0)-prime
        stats["empty" if not rho else "occupied"] += 1
        stats["extra"] += max(0, sites[label]-2)
    assert stats["extra"]
    print("local controls", changes, dict(stats))


def tail_controls():
    norm_tests = 0
    guards = (13, 23, 29, 31, 37)
    for j in (1, 2, 3, 4):
        def weight(p, k):
            mass = F(k*(p-1), p*p)
            return mass/(1-mass)

        for p in guards:
            assert weight(p, 2*j) >= (1+weight(p, 2))**j-1
            actual = sum(any((u+i) % p == 0 and (u+i) % (p*p)
                             for i in range(2*j)) for u in range(p*p))
            assert actual == 2*j*(p-1)
        for cutoff in (13, 30, 55, 200, 500):
            pair = joint = F(0)
            for marks in product((False, True), repeat=len(guards)):
                selected = [p for p, included in zip(guards, marks) if included]
                d = prod(selected)
                if d <= cutoff:
                    pair += prod(weight(p, 2) for p in selected)
                if d <= cutoff**j:
                    joint += prod(weight(p, 2*j) for p in selected)
            assert joint >= pair**j
            norm_tests += 1
    # Both branches of the success-weighted exponential recursion.
    laws = (((0, False), (1, True), (7, False)), ((4, True), (1, False), (2, True)))
    tests = 0
    for length in range(1, 5):
        for order in product(range(2), repeat=length):
            for x in (F(11, 10), F(3, 2)):
                upper = F(0)
                for axis in reversed(order):
                    law = laws[axis]
                    mgf = sum(x**k for k, _ in law)/3
                    win = F(sum(good for _, good in law), 3)
                    upper = step(upper, mgf, win, win, x)
                exact = F(0)
                for draw in product(range(3), repeat=length):
                    total = 0
                    for axis, sample in zip(order, draw):
                        k, win = laws[axis][sample]
                        total += k
                        if win:
                            exact += x**total
                            break
                assert exact/3**length <= upper
                tests += 1
    print("normalizer and stopped controls", norm_tests, tests)


def step(later, mgf, lower, upper, x):
    if later < 1:
        return mgf+(1-upper)*(later-1)
    assert later >= 1
    return mgf+(mgf-x*lower)*(later-1)


def normalizer(z, theta, expanded):
    assert 1+z*LOG2 < 2**27
    error_bits = (2*z+27*(4*128-2) if expanded else 4*z+27*(2*128-2))
    assert 4+2944+error_bits-S < -4500
    assert 12*arb("2.5")**128/factorial(128) < arb(2)**-500
    target = 3*B_HIGH*(arb(1)/(Q-1)).exp()/(z*LOG2-3*64)
    assert target*(1+arb(2)**-450) < theta
    assert target > arb(2)**-22


def coefficients(n, theta):
    # Raw factorial moments through degree 128, including the first marginal.
    moments = [arb(0)]*129
    moments[0] = arb(1)
    moments[1] = n*OCC
    for j in range(1, 65):
        moments[2*j] = (n*n*theta*j)**j
    for k in range(3, 128, 2):
        moments[k] = moments[k-1]+(moments[k-1]*moments[k+1]).sqrt()
    return [term/factorial(k) for k, term in enumerate(moments)]


def moment_bound(n, coeff, x):
    value = coeff[-1]*x**(n-128)
    for term in reversed(coeff[:-1]):
        value = term+(x-1)*value
    return value


def calendar(sizes, theta, comparison):
    eps = arb("1e-6")
    distinct = set(sizes)
    lower = {n: n*(1-eps)*P_LO-arb("12.000099")*n*(n-1)*P_HI**2/2 for n in distinct}
    upper = {n: n*(1+eps)*P_HI for n in distinct}
    slots = sum(sizes)
    success = 1-prod(1-lower[n] for n in sizes)
    room = (success-arb(".502002")-slots*P_HI/2**23-arb(2)**-59-arb(2)**-259)
    assert room > 0
    coeff = {n: coefficients(n, theta) for n in distinct}
    best = {}
    for j in range(1, 513):
        x = 1+arb(j)/max(sizes)
        bounds = {n: moment_bound(n, coeff[n], x) for n in distinct}
        full = prod(bounds[n] for n in sizes)
        stopped = arb(0)
        for n in reversed(sizes):
            stopped = step(stopped, bounds[n], lower[n], upper[n], x)
        for name, excess in (("full", full-1), ("stopped", stopped-success)):
            limit = int(((1+excess/room).log()/x.log()).ceil().unique_fmpz())-1
            assert excess/(x**(limit+1)-1) < room
            if name not in best or limit < best[name][0]:
                best[name] = limit, j
    fixed = (75*86400+1+2*(1+(2*R-1)*arb(".0066899224"))
             +110880932*arb(".005")+4700*len(sizes)+slots*arb(".0010003"))
    print("theta, starts, net, occupied caps and j", float(theta), len(sizes), float(room+.5), best)
    for name, (limit, _) in best.items():
        cost = fixed+2*limit
        print(name, "returns, seconds per return, years, saved %, speedup",
              2*limit, float((31557600-fixed)/(2*limit)), float(cost/31557600),
              float(100*(1-cost/(fixed+comparison))), float((fixed+comparison)/cost))


def tails():
    for z, theta, expanded in ((55350000, arb("8.6e-7"), False),
                               (110720000, arb("4.3e-7"), True)):
        normalizer(z, theta, expanded)
        calendar([65536, 65536, 131072]+[262144]*32, theta, 45865100)
        calendar([65536]*256, theta, 16840657)


if __name__ == "__main__":
    physical()
    local_controls()
    tail_controls()
    tails()
