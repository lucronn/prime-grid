"""Rotated Gaussian coordinates, lifted carries and rectangular counts."""

from collections import Counter
from itertools import product
from math import gcd, isqrt
from random import Random

import numpy as np
from flint import arb, ctx

from prime_norm_window_turns import positive


BRANCHES = tuple(product((1, 7), (5, 11)))


def energy(c, x):
    return x*(12*x+c)


def oriented(m, c, d, x0=0, y0=0):
    value, remainder = divmod(2*m-c*c-d*d, 48)
    assert not remainder
    return c+24*x0, d+24*y0, value-energy(c, x0)-energy(d, y0)


def roots(c, d, target, modulus):
    inverse = [-1]*modulus
    for y in range(modulus):
        index = energy(d, y) % modulus
        assert inverse[index] == -1
        inverse[index] = y
    result = [inverse[(target-energy(c, x)) % modulus] for x in range(modulus)]
    assert len(set(result)) == modulus
    return result


def orientation_test():
    stats = Counter()
    for m in range(13, 12000, 24):
        total = 0
        for c, d in BRANCHES:
            a, b, target = oriented(m, c, d)
            limit = isqrt(2*m)//24+2
            for x in range(-limit, limit+1):
                for y in range(-limit, limit+1):
                    if energy(a, x)+energy(b, y) == target:
                        assert (24*x+c)**2+(24*y+d)**2 == 2*m
                        total += 1
                        stats["signed solutions"] += 1
                        stats["negative indices"] += x < 0 or y < 0
        assert total == positive(m, 4)
        stats["labels"] += 1
    print("orientation", dict(stats))


def order_p(n, p):
    assert n
    valuation = 0
    while n % p == 0:
        n //= p
        valuation += 1
    return valuation


def carry_test():
    stats = Counter()
    random = Random(4155)
    for p, exponent in ((2, 4), (3, 1)):
        for k in range(1, 8 if p == 2 else 5):
            q = p**k
            modulus = p*q
            for c, d in BRANCHES:
                a, b, target = oriented(13+24*random.randrange(1000), c, d,
                                         random.randrange(-30, 31), random.randrange(-30, 31))
                low = roots(a, b, target, modulus)
                digits = np.array([y//q for y in low])
                for x in range(modulus):
                    num = energy(a, x)+energy(b, low[x] % q)-target
                    assert num % q == 0 and (num//q+b*digits[x]) % p == 0
                    stats["quotients"] += 1
                for h in range(1, modulus):
                    t = order_p(h, p)
                    change = digits != np.roll(digits, -h)
                    density = int(change.sum())
                    assert density*(8 if p == 2 else 3) >= modulus
                    stats["shifts"] += 1
                    if h < q:
                        wrong = int(np.count_nonzero(digits[:q] != np.roll(digits[:q], -h)))
                        stats["wrong wrap"] += p*wrong != density
                    if 2*t+exponent <= k:
                        size = p**t
                        bias = p**(t+exponent)
                        for r in range(size):
                            sample = change[r::size]
                            count = int(sample.sum())
                            if p == 2:
                                assert abs(2*count-len(sample))*bias <= 2*len(sample)
                            else:
                                assert 2*count*bias >= (bias-1)*len(sample)
                            stats["prefixes"] += 1
                    elif t <= k-exponent:
                        assert p*density == (p-1)*modulus
                        stats["uniform"] += 1
                    elif t == k:
                        assert density == modulus
                        stats["top"] += 1
                    for _ in range(3):
                        x = random.randrange(modulus)
                        z = random.randrange(1, modulus)
                        delta = (low[(x+h+z) % modulus]+low[x]
                                 -low[(x+z) % modulus]-low[(x+h) % modulus]) % modulus
                        predicted = min(k+1, t+order_p(z, p)+exponent)
                        assert (order_p(delta, p) if delta else k+1) == predicted
                        stats["differences"] += 1
    assert stats["wrong wrap"] and stats["uniform"]
    print("carry", dict(stats))


def lifted_phase():
    """Use a deeper modulus to check the exact nonresonance boundary."""
    random = Random(157)
    stats = Counter()
    for p, exponent, alpha in ((2, 4, 3), (3, 1, 1)):
        modulus = p**(15 if p == 2 else 10)
        a, b, target = oriented(37, 7, 11, -7, 13)
        f = roots(a, b, target, modulus)
        for _ in range(5000):
            x = random.randrange(modulus)
            h = p**random.randrange(5)
            u = random.randrange(1, 200)
            v = random.randrange(1, 200)
            def mixed(z):
                return (f[(z+u+v) % modulus]-f[(z+u) % modulus]
                        -f[(z+v) % modulus]+f[z % modulus])
            first = mixed(x)
            second = mixed(x+h)
            shift = exponent+order_p(u*v, p)
            assert (second-first) % gcd(modulus, p**(shift+alpha)*h) == 0
            for depth in (order_p(h, p)+alpha-1, order_p(h, p)+alpha+1):
                error = (second-(1+p**depth)*first) % modulus
                expected = p**(shift+depth)
                valid = gcd(error, modulus) == gcd(expected, modulus)
                if depth < order_p(h, p)+alpha:
                    assert valid
                    stats["nonresonant"] += 1
                else:
                    stats["wrong unrestricted"] += not valid
    assert stats["wrong unrestricted"]
    print("mixed phases", dict(stats))


def rectangles():
    random = Random(9363)
    stats = Counter()
    for two, three in product(range(6), range(4)):
        n = 2**two*3**three
        for c, d in BRANCHES:
            a, b, target = oriented(61, c, d, -7, 5)
            f = roots(a, b, target, n)
            sites = np.zeros((n, n))
            sites[np.arange(n), f] = 1
            combined = np.fft.fft2(sites)
            coordinates = np.arange(n)
            divisor = np.gcd(np.gcd.outer(coordinates, coordinates), n)
            cond = 2**min(two, 4)*3**min(three, 1)
            bound = np.sqrt(n*divisor*cond)
            assert np.max(abs(combined)-bound) < 1e-7
            stats["characters"] += n*n
            for _ in range(4):
                start, origin = random.randrange(-n, n), random.randrange(-n, n)
                w, h = random.randrange(1, 3*n+1), random.randrange(1, 3*n+1)
                x_weight = np.bincount(np.arange(start, start+w) % n, minlength=n)
                y_weight = np.bincount(np.arange(origin, origin+h) % n, minlength=n)
                exact = sum(int(x_weight[x])*int(y_weight[f[x]]) for x in range(n))
                fourier = np.fft.fft(x_weight) @ (combined.conj() @ np.fft.fft(y_weight))/n**2
                assert abs(fourier-exact) < 1e-7
                assert abs(exact-w*h/n) <= 100*n**.5*(1+np.log(n))**2
                stats["rectangles"] += 1
                stats["multiple periods"] += w > n or h > n
                if n <= 36:
                    direct = sum((energy(a, x)+energy(b, y)-target) % n == 0
                                 for x in range(start, start+w) for y in range(origin, origin+h))
                    assert direct == exact
                    stats["direct"] += 1
    print("rectangles", dict(stats))


def physical():
    with ctx.workprec(144):
        for p, exponent, multiplier in ((2, 4, arb(1)), (3, 1, arb(27)/16)):
            log_bound = 166096390*arb(2).log()+arb(p).log()+1
            error = 8*multiplier*arb(p**(1+exponent)).sqrt()/(4096*(1-1/arb(p).sqrt()))
            assert error < arb(".04")
            cutoff = p*4096*log_bound**3
            assert cutoff < arb(2)**96
            assert 166096390//2-96-1 >= 83048098
            print("aligned", p, float(error), "log overhead", float(cutoff.log()/arb(2).log()))
        assert 100*(1+arb(2).log()*200000000)**2 < arb(2)**62
        assert 2*150000040-200000000 > 100000000+62
        assert 166096390-150000040-4 > 16096340
        assert 2**20+200000000//20 < 11050000
        assert 5*arb(11050001).sqrt()/arb(2).log() < 30000
        assert 2*155600000-200000000-24 > 100000000+11050000+30000+70
        assert 166096390-155600000-4 > 10496380


def arc_cover():
    stats = Counter()
    planted = [((24*300+c)**2+(24*600+d)**2)//2 for c, d in BRANCHES]
    for m in (10**8+21, 10**9+21, 10**10+21, *planted):
        assert m % 24 == 13
        radius = isqrt(2*m)
        for c, d in BRANCHES:
            _, _, target = oriented(m, c, d)
            xs = [x for x in range(radius//72-1, radius//48+1)
                  if 2*m <= 9*(24*x+c)**2 and 4*(24*x+c)**2 <= 2*m]
            floor = {x: (isqrt(2*m-(24*x+c)**2)-d)//24 for x in xs}
            stats["centers"] += len(xs)
            direct = [x for x in xs if energy(c, x)+energy(d, floor[x]) == target]
            found = []
            pending = [(xs[0], xs[-1])]
            leaves = 0
            while pending:
                left, right = pending.pop()
                width = right-left+1
                height = floor[left]-floor[right]+1
                assert width <= 3*height+1
                n = (4, 9, 5, 7, 12)[(left+width) % 5]
                if gcd(n, m) > 1:
                    n = 4
                second = {energy(d, y) % n for y in range(floor[right], floor[right]+min(n, height))}
                possible = any((target-energy(c, x)) % n in second
                               for x in range(left, left+min(n, width)))
                if not possible or left == right:
                    leaves += 1
                    assert width <= 3*n+1
                    if possible:
                        stats["emitted"] += 1
                        if energy(c, left)+energy(d, floor[left]) == target:
                            found.append(left)
                    continue
                mid = (left+right)//2
                pending.extend([(left, mid), (mid+1, right)])
            assert sorted(found) == direct and len(xs) <= 37*leaves
            stats["leaves"] += leaves
            stats["hits"] += len(found)
    assert stats["hits"] >= len(planted)
    print("arc", dict(stats))


def mixed_moduli():
    stats = Counter()
    for two, three, five, seven in product((1, 2, 4), (1, 3), (1, 5, 25), (1, 7)):
        n = two*three*five*seven
        if n > 360:
            continue
        copies = 2**((five > 1)+(seven > 1))
        for m in (13, 37, 61):
            assert gcd(n, m) == 1
            c, d, target = oriented(m, 7, 11, -2, 3)
            axis = np.arange(n)
            exact = (energy(c, axis[:, None])+energy(d, axis)-target) % n == 0
            spectrum = np.fft.fft2(exact)
            common = np.gcd(np.gcd.outer(axis, axis), n)
            cap = copies*np.sqrt(two*three*n*common)
            assert np.max(abs(spectrum)-cap) < 1e-7
            expected = n
            if five > 1:
                expected = expected//5*4
            if seven > 1:
                expected = expected//7*8
            assert int(exact.sum()) == expected
            stats["mixed frequencies"] += n*n
            stats["nonzero axes"] += int((abs(spectrum[1:, 0]) > 1e-6).sum())
            stats["nonprimitive needed"] += int((abs(spectrum) > copies*(two*three*n)**.5+1e-6).sum())
            # Test every translated square at a few widths, including wraps.
            doubled = np.tile(exact, (2, 2))
            prefix = np.pad(doubled.astype(int), ((1, 0), (1, 0))).cumsum(0).cumsum(1)
            for w in sorted({n} | {1 << j for j in range(n.bit_length())}):
                areas = (prefix[w:w+n, w:w+n]-prefix[:n, w:w+n]
                         -prefix[w:w+n, :n]+prefix[:n, :n])
                assert 0 <= areas.min() <= expected*w*w/n**2 <= areas.max()
                stats["square tests"] += n*n
                stats["every square occupied"] += int(areas.min() > 0)
    assert stats["nonzero axes"] and stats["nonprimitive needed"]
    print("mixed", dict(stats))


if __name__ == "__main__":
    orientation_test()
    carry_test()
    lifted_phase()
    rectangles()
    mixed_moduli()
    arc_cover()
    physical()
