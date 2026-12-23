"""Wrapped trial positions and a fixed-density direct discovery calendar."""

from collections import Counter
from decimal import Decimal as D
from fractions import Fraction
from itertools import product
from math import ceil, comb, gcd, log, sqrt
from random import Random

from flint import fmpz

from prime_near_depth import HEIGHT, LN2, YEAR, supply, test_seconds
from quadratic_line_stride import gaps, minimum, strikes


R = 2**2040
WORD = 2**64
DENSITY = D("3.6999")/(HEIGHT*LN2)
DEPTHS = range(58, 63)
ACTIVE = {j: ceil(supply(j)[3]) for j in DEPTHS}
MAX_LENGTH = 2**24


def wrap_line(start, step, period, n):
    """Get the mediant of the two Farey neighbors of order n-1."""
    u, v, _, _ = gaps(step, period, n)
    left = u*step//period
    right = (v*step+period-1)//period
    assert u*right-v*left == 1
    b, q = left+right, u+v
    assert n <= q < 2*n and gcd(b, q) == 1
    j, _ = minimum(start, step, period, n)
    return -j*b % q, b, q


def enumerate_hits(a, b, modulus, n, width):
    if width >= modulus:
        return set(range(n))
    assert modulus//gcd(b, modulus) >= n
    return set(strikes(a, b, modulus, n, width, gaps(b, modulus, n)))


def check_root(start, step, period, n, line, p, root, word, stats):
    a, b, q = line
    inv = pow(period, -1, p)
    c, d = (start-root)*inv % p, step*inv % p
    exact = enumerate_hits((a-q*c) % (q*p), (b-q*d) % (q*p), q*p, n, q)
    if (b-q*d) % p == 0:
        stats["singular"] += 1
    inverse = pow(p, -1, period)
    offset, slope = (start-root)*inverse % period, step*inverse % period
    limit = (period-1-root)//p+1
    old = enumerate_hits(offset, slope, period, n, limit)
    assert old == exact
    z, h0 = offset*word//period, slope*word//period
    if period >= word*p:
        assert z == (((-c) % p)*word+start*word//period)//p
        assert h0 == (((-d) % p)*word+step*word//period)//p
    h = h0 | 1
    shift = n-1 if h0 & 1 else 0
    width = (word+p-1)//p
    if n <= word:
        proposals = enumerate_hits((z+shift) % word, h, word, n, n-1+width)
    else:
        proposals = set(range(n))
    assert exact <= proposals
    verified = {i for i in proposals if (c+i*d-(a+i*b)//q) % p == 0}
    assert verified == exact
    if period <= 16 or n <= 1024:
        direct = {i for i in range(n) if (start+i*step) % period % p == root}
        assert exact == direct
    assert all((start+i*step) % period % p == root for i in verified)
    stats["unpadded misses"] += sum((z+i*h) % word >= width for i in exact)
    stats["roots"] += 1
    stats["hits"] += len(exact)
    stats["extra"] += len(proposals)-len(exact)


def check_wraps():
    tiny = Counter()
    for period in (4, 8, 16):
        inputs = product(range(period), range(1, period, 2), range(2, period+1))
        for start, step, n in inputs:
            line = wrap_line(start, step, period, n)
            a, b, q = line
            for i in range(n):
                actual = (start+i*step)//period
                assert actual == (a+i*b)//q
                tiny["intercept fails"] += actual != i*b//q
                tiny["wrap checks"] += 1
            for p in (3, 5, 7):
                for r in range(p):
                    check_root(start, step, period, n, line, p, r, min(period, 8), tiny)
    assert all(tiny[k] for k in ("intercept fails", "singular", "unpadded misses"))
    print("toy", dict(tiny))

    rng = Random(204)
    large = Counter()
    for n in (257, 1024, 2**20+37, MAX_LENGTH):
        start, step = rng.randrange(R), rng.randrange(R) | 1
        line = wrap_line(start, step, R, n)
        for bits in (16, 32, 50, 58, 62):
            p = 2**bits-1
            while p % 8 not in (1, 7) or not fmpz(p).is_prime():
                p -= 2
            for i in (0, n-1, rng.randrange(n), None):
                root = rng.randrange(p) if i is None else (start+i*step) % R % p
                check_root(start, step, R, n, line, p, root, WORD, large)
    assert large["hits"] >= 60 and large["unpadded misses"]
    print("2040-bit", dict(large))


def check_caps():
    # Over all three-state populations on eight slots, draw five and test at most two.
    masks = [sum(1 << ((a+i*b) % 8) for i in range(5))
             for a in range(8) for b in (1, 3, 5, 7)]
    cases = 0
    for survivors in range(256):
        sizes = [(mask & survivors).bit_count() for mask in masks]
        mean = Fraction(5*survivors.bit_count(), 8)
        assert sum(sizes) == 32*mean
        assert sum(x*(x-1) for x in sizes) <= 32*mean**2
        debit = sum(Fraction(max(0, x-2), max(1, x)) for x in sizes)
        if mean <= 2:
            margin = float(2-mean)
            assert float(debit/32) <= (sqrt(float(mean)+margin**2)-margin)/4+1e-14
        marks = survivors
        while True:
            kept = [(mask & marks).bit_count() for mask in masks]
            loss = sum(Fraction(comb(x-y, 2), comb(x, 2))
                       for x, y in zip(sizes, kept) if x > 2 and y > 0)
            assert loss <= debit
            z = Fraction(5*marks.bit_count(), 8)
            assert sum(y > 0 for y in kept) >= 32*(z-z*z/2)
            cases += 1
            if marks == 0:
                break
            marks = (marks-1) & survivors
    assert cases == 3**8
    # A four-position prefix with stride one oversamples the adjacent pair 0,1.
    assert sum({0, 1} <= {(a+i) % 8 for i in range(4)} for a in range(8)) == 3
    assert Fraction(3, 8) > Fraction(4, 8)**2
    one = Fraction(sum(mask & 1 != 0 for mask in masks), 32)
    assert one < 1-(1-one)**2
    print("cap populations", cases, "identical vs independent", one, 1-(1-one)**2)


def per_block(n, depth, scale, rho, discard=False):
    """Continuous score for binary search, plus the integer survivor allocation."""
    z = n*rho
    assert 0 < z < 1
    mu = n*(2.999/depth+3e-18)
    cap = ceil(mu+scale*sqrt(mu))
    debit = (sqrt(1+scale**2)-scale)/(2*(sqrt(mu)+scale))
    if discard:
        debit = 1/(1+scale**2)
    success = z-z*z/2-debit-2**-16-2**-70
    return max(0.0, success), cap


def size_for(blocks, first, later, scale, rho, discard):
    def clears(k):
        n = 1000*k
        a, _ = per_block(n, first, scale, rho, discard)
        b, _ = per_block(n, later, scale, rho, discard)
        return 1-(1-a)*(1-b)**(blocks-1) >= .502002

    low, high = 0, MAX_LENGTH//1000
    if not clears(high):
        return None
    while high-low > 1:
        middle = (high+low)//2
        if clears(middle):
            high = middle
        else:
            low = middle
    assert clears(high) and (low == 0 or not clears(low))
    return high*1000


def cpu_seconds(n, depth, price):
    count = ACTIVE[depth]
    # Expected number of inspected ranks, summing the two roots over each prime.
    extra = 2*count*n*n
    cap = 65536*3*n+(65536*extra+WORD-1)//WORD
    random_bytes = 510+16*n
    fixed = 1060+80*ceil(random_bytes/41524201)
    ticks = (fixed*10**9+1000300*n+5*2**depth+price*1000*count+250*cap)
    return D(ticks)/10**9


def budget(policy, price, ms):
    blocks, n, first, later, scale, ma, mb = policy
    primary, replay = test_seconds(D(ms)/1000)
    primary += 1
    total = ma+(blocks-1)*mb
    initial = cpu_seconds(n, first, price)+total
    recurring = cpu_seconds(n, later, price)
    # Among blocks two onward the critical suffix is linear in the start index.
    finish = max(initial+total*primary, initial+recurring+(blocks-1)*mb*primary,
                 initial+(blocks-1)*recurring+mb*primary)
    return (finish+75*86400+replay+1)/YEAR


def check_score(policy, rho, discard):
    blocks, n, first, later, scale, ma, mb = policy

    def score(length):
        failure = D(1)
        z = length*rho
        for depth, times, m in ((first, 1, ma), (later, blocks-1, mb)):
            mu = length*(D("2.999")/depth+D("3e-18"))
            c = D(scale)
            if length == n:
                assert m == ceil(mu+c*mu.sqrt())
            if discard:
                debit = 1/(1+c*c)
            else:
                debit = ((1+c*c).sqrt()-c)/(2*(mu.sqrt()+c))
            prob = z-z*z/2-debit-D(2)**-16-D(2)**-70
            failure *= (1-max(D(0), prob))**times
        return 1-failure-D(".002002")

    before, after = score(n-1000), score(n)
    assert before < D(".5") <= after
    return f"{before:.10f}", f"{after:.10f}"


def search(rho, prices, discard=False):
    policies = []
    for blocks in range(3, 17):
        for first in DEPTHS:
            for later in range(first, 63):
                for scale in (.5, 1, 2, 4):
                    n = size_for(blocks, first, later, scale, float(rho), discard)
                    if n is None:
                        continue
                    ma = per_block(n, first, scale, float(rho), discard)[1]
                    mb = per_block(n, later, scale, float(rho), discard)[1]
                    policies.append((blocks, n, first, later, scale, ma, mb))
    print("density", float(rho), "discard", discard, "feasible", len(policies))
    for price, ms in product(prices, (0, 1)):
        if not policies:
            return
        years, winner = min((budget(x, price, ms), x) for x in policies)
        equal = min(budget(x, price, ms) for x in policies if x[2] == x[3])
        signs = check_score(winner, rho, discard)
        print(price, ms, f"{years:.4f}", winner, signs, "equal", f"{equal:.4f}")


def floor_checks():
    # Hypergeometric placement bound, rounded against the strategy.
    raw = D("2.995")/62-D("3e-18")
    rate = (DENSITY+1/D(R))/(raw-D(3000000)/R)
    tests = ceil((D(1)-D(".502002")).ln()/(1-rate).ln())
    assert tests <= 3000000
    for ms in (0, 1):
        primary, replay = test_seconds(D(ms)/1000)
        years = (tests*(primary+1)+replay+1+75*86400)/YEAR
        print("TF62 hidden flag floor", tests, ms, f"{years:.6f}")
    z = MAX_LENGTH*DENSITY
    assert z-z*z/2 < D(".5")
    print("one block best occupancy bound", float(z-z*z/2))


if __name__ == "__main__":
    check_wraps()
    check_caps()
    floor_checks()
    search(DENSITY, (3, 6, 12, 40))
    search(DENSITY*D(".9"), (6,))
    search(DENSITY, (6,), discard=True)
