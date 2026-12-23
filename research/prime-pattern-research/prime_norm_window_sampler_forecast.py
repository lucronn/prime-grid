"""Forecast limits from joint first-hit records of the 768-segment cubic draw."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb, factorial, isqrt, prod

from flint import arb, ctx

from prime_norm_window_sampler_bulk import START_BITS
from prime_norm_window_sampler_occupancy import V_MAX, V_MIN, interval
from prime_norm_window_sampler_thin import shifts

WIDTH = 16384
SEGMENTS = 768
N = WIDTH*SEGMENTS
PIVOT = 2**24
TOP = 2**32
EARLY = 22_686_216


def moments(n):
    """Power sums through floor(n/k) for square n, orders zero to three."""
    root = isqrt(n)
    assert root**2 == n
    keys = [n//i for i in range(1, root+1)] + list(range(root-1, 0, -1))
    table = {}
    for v in keys:
        t = v*(v+1)//2
        table[v] = (v-1, t-1, t*(2*v+1)//3-1, t*t-1)
    for p in range(2, root+1):
        b0,b1,b2,b3 = table[p-1]
        if table[p][0] == b0:
            continue
        p2 = p*p
        p3 = p2*p
        for v in keys:
            if v < p2:
                break
            s0,s1,s2,s3 = table[v//p]
            u0,u1,u2,u3 = table[v]
            table[v] = (u0-(s0-b0), u1-p*(s1-b1),
                        u2-p2*(s2-b2), u3-p3*(s3-b3))
    return table


def prime_masses():
    """Reciprocal mass via the exact quartic Chebyshev remainder in each slice."""
    table = moments(TOP)
    assert table[TOP][0] == 203_280_221
    initial = arb(0)
    for k in range(256, 4096):
        start, end = table[TOP//(k+1)], table[TOP//k]
        n = end[0]-start[0]
        if n:
            initial += n*(arb(end[1]-start[1])/n).log()
    print('early product bits upper', float(initial/arb(2).log()))
    assert initial < EARLY*arb(2).log()
    for k in range(1, 256):
        lo, hi = TOP//(k+1), TOP//k
        n, s1, s2, s3 = [u-v for u, v in zip(table[hi], table[lo], strict=True)]
        h = 2*k+1
        a = arb(2*k*(k+1))/TOP
        total = (32*h**3-16*h)*a*n+(8-48*h*h)*a**2*s1+32*h*a**3*s2-8*a**4*s3
        norm = 8*h**4-8*h**2+1
        yield n, arb(TOP)/(k+1), arb(TOP)/k, total/(norm+1), total/(norm-1)


def slices():
    ln2 = arb(2).log()
    gamma = (-arb.const_euler()).exp()
    main = pair = pair_max = triple = tangent = arb(0)
    diagonal2 = diagonal3 = total = arb(0)
    for n, low, high, lower, upper in prime_masses():
        total += upper
        t_lo, t_hi = low.log()/ln2, high.log()/ln2
        correction = 1/(2*low.log()**2)
        s_lo = gamma/(ln2*arb(V_MAX)*(1+correction))
        s_hi = gamma/(ln2*arb(V_MIN)*(1-correction))
        w_min, w_max = 3-5*N/(2*low), 3-5*N/(2*high)
        assert w_min > 0
        # Jensen below and the endpoint chord above for reciprocal powers.
        a, b = 1/high, 1/low
        lower2 = lower**2/n
        upper2 = (a+b)*upper-n*a*b
        lower3 = lower**3/n**2
        upper3 = (a*a+a*b+b*b)*upper-n*a*b*(a+b)
        w_pair = 3*lower2-5*N*upper3/2
        assert w_pair > 0
        main += (3*upper-5*N*lower2/2)*s_hi*N
        pair += w_pair*s_lo**2*comb(WIDTH, 2)*SEGMENTS**2/t_hi
        pair_max += (3*upper2-5*N*lower3/2)*s_hi**2*N**2/(2*t_lo)
        triple += upper*s_hi**3*N**3*w_max/(6*t_lo**2*low**2)
        tangent += upper2*2*(5*N//8)**2*t_hi
        # Factorial-moment bounds for one residue across all segments.
        theta = arb("1.003")*N/low
        m2 = theta+theta**2/2
        m3 = theta/3+theta**2+theta**3/6
        m4 = 5*theta**2/6+theta**3/2+theta**4/24
        m5 = theta**2/3+2*theta**3/3+theta**4/6+theta**5/120
        weight = upper*(t_hi*w_max)**2*N
        diagonal2 += weight*(2*m2+3*m3)/2
        diagonal3 += weight*(3*m3+12*m4+10*m5)/3
    print('reciprocal mass upper, main, pair lower and upper, triple, tangent, diagonal SD',
          *map(float, (total, main, pair, pair_max, triple, tangent,
                       diagonal2.sqrt(), diagonal3.sqrt())))
    assert total < arb(".29")
    mean = EARLY+main-pair+triple+tangent
    assert mean < 216_362_685
    return mean, ((2, pair_max, diagonal2), (3, triple, diagonal3))


def budgets():
    two = arb(2)
    movement, bad, _ = shifts()
    survival = arb(".624")
    assert interval(32)[0] > survival
    assert 1+3*movement*TOP/WIDTH < arb("1.003")
    # Complete-period approximation errors for up to six prescribed addresses.
    assert 6**200*2**500 < factorial(200)
    assert 4*SEGMENTS*two**(32*202-START_BITS) < two**-1000
    assert (11*two**-40).exp()/(1-two**-24)**3 < 1+4*two**-24
    mean, pieces = slices()
    weight_cap = 32*arb(".29")
    sd = (3*weight_cap/2)*(N*(1+movement)/(1-movement)).sqrt()+two**-100
    bounds = []
    for r, maximum, diag in pieces:
        inflation = (1+(1/survival-1)*r/WIDTH)**r*(1+4*two**-24)
        clipped = r/(PIVOT*survival**r)
        mean += clipped*maximum+two**-100
        piece = ((inflation-1+2*clipped)*maximum**2+diag+two**-100).sqrt()
        bounds.append(piece)
        sd += piece
    assert mean < 216_362_690 and sd < 231_000
    # Repeated indices on different segments in the triple correction.
    repeat = (1+2*TOP*movement/((SEGMENTS-1)*(1-movement))+two**-100)
    mixed = 3*repeat*pieces[1][1]/(WIDTH*survival**3)
    assert mixed < 620
    print('mean, pair SD, triple SD, total SD, repeated triple',
          *map(float, (mean, *bounds, sd, mixed)))
    rough = N*weight_cap
    flat = SEGMENTS*(1/(2*arb(PIVOT)**2)+two**-100)
    assert flat < two**-39
    prime_bound = arb(".02528726")
    p = 32*two.log()
    assert 1/(arb.const_euler().exp()*(p+1/(2*p))) > prime_bound
    endpoint = 1+two**-450
    shift = (SEGMENTS-1)*bad

    def ceiling(window_bits, level, excess, reserve, penalty):
        # All input parameters here are in thousands of bits.
        stop = START_BITS-1000*(window_bits+2*(excess+level)+2)
        assert stop+48+2*(1000*(excess+level)+1)+1000*window_bits < START_BITS-1000
        retained = arb(1000*excess)**2/((1000*excess)**2+32*rough)
        scale = 1000*reserve/(32*rough)
        mgf = (rough/32*((32*scale).exp()-1-32*scale)-1000*reserve*scale).exp()
        slack = stop-mean-1000*(reserve+penalty)
        assert slack > 0
        shock = sd**2/(sd**2+slack**2)
        losses = flat+shock+mixed/(1000*penalty)+endpoint*mgf/retained+shift+arb("1.328e-10")
        cap = endpoint/(retained*prime_bound*1000*level*two.log())
        guesses = int(((arb(".5")-losses)/cap).ceil().unique_fmpz())
        print('window, stopping budget, losses, per guess, two guesses, required guesses',
              window_bits, stop, float(losses), float(cap), float(losses+2*cap), guesses)
        return losses+2*cap, guesses

    assert ceiling(100, 70, 70, 260, 200)[0] < arb(".02243")
    assert ceiling(1000, 40, 60, 240, 100)[0] < arb(".05544")
    assert ceiling(2000, 20, 40, 200, 20)[0] < arb(".4451")
    assert ceiling(100, 650, 160, 200, 50)[1] >= 3725
    assert ceiling(1000, 310, 120, 200, 50)[1] >= 1379


def controls():
    """Check stopped paths and repeated-index corrections on small integer arrays."""
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53,
             59, 61, 67, 71, 73, 79, 83, 89, 97)
    for top, results in moments(100).items():
        assert results == tuple(sum(p**k for p in small if p <= top) for k in range(4))
    positions = (0, 1, 2, 0, 1, 2, 0, 1, 2)
    for mask in range(1, 1 << len(positions)):
        group = [x for j, x in enumerate(positions) if mask >> j & 1]
        pairs = sum(x != y for x, y in combinations(group, 2))
        triples = sum(len(set(t)) > 1 for t in combinations(group, 3))
        assert len(group)-pairs+triples >= 1
    primes = (7, 11, 13)
    period = prod(primes)
    powers = {(p, hit, n): p**(period if hit else 2*n*(period//p))
              for p in primes for hit in (True, False) for n in range(7)}
    tested = stopped = 0
    for shifts in ((0, 0, 1, 7, 11, 13), (0, 5, 10, 15, 20, 25)):
        for threshold in (2, 5, 8, 12):
            cutoff = 2**(threshold*period)
            observed = Counter()
            expected = {}
            for a in range(period):
                active = set(range(len(shifts)))
                price = 1
                weight = Fraction(1)
                history = []
                for p in primes:
                    roots = {-shifts[i] % p for i in active}
                    hit = {i for i in active if (a+shifts[i]) % p == 0}
                    history.append(tuple(sorted(hit)))
                    price *= powers[p, bool(hit), len(roots)]
                    if hit:
                        active -= hit
                        weight /= p
                    else:
                        weight *= Fraction(p-len(roots), p)
                    if price > cutoff:
                        stopped += 1
                        break
                path = tuple(history)
                observed[path] += 1
                assert expected.setdefault(path, weight) == weight
                tested += 1
            assert all(observed[path] == weight*period for path, weight in expected.items())
    print('mixed groups, stopped-path trials, early or terminal crossings', 511, tested, stopped)


if __name__ == "__main__":
    with ctx.workprec(192):
        controls()
        budgets()

