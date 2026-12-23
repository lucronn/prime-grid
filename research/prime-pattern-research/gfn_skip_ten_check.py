"""Lower bounds on side information in a local generalized Fermat square carry."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, gcd, isqrt, prod
from random import Random

from structure import progression_primes, strong_prime_check


N = 1 << 21
L = 1 << 14
PAD = 1 << 52
CAPS = (1_103_626_241, (1 << 31)-1, (1 << 32)-1)
BASES = (16*55_826_137_939, 16*56_032_534_376)
EPS = F(26524, 10**9)
RISK = F(2, 10**11)
MARKERS = 260
HIGH = N//4-MARKERS
BAND = 2426
GUARD = 3432


def tail(n, radius):
    """Wallis at center, then sum the next 512 masses strictly past radius."""
    k = n//2
    assert n == 2*k and radius+512 < k
    scale = 1 << 64
    center = F(isqrt(7*scale**2//(22*k+11)), scale)
    term = prod(range(k-radius, k+1))
    denom = prod(range(k+1, k+radius+2))
    total = term
    for j in range(radius+2, radius+513):
        term *= k-j+1
        denom *= k+j
        total = total*(k+j)+term
    lower = 2*center*F(total, denom)

    # Independent downward recurrence starting with Pr(Bin(0,1/2)=0).
    scale = 1 << 128
    weight = scale
    for i in range(1, k+1):
        weight = weight*(2*i-1)//(2*i)
    mass = 0
    for j in range(1, radius+4097):
        weight = weight*(k-j+1)//(k+j)
        if j > radius:
            mass += 2*weight
    direct = F(mass, scale)
    print("Trials, radius, strict tail lower bounds", n, radius, float(lower), float(direct))
    assert lower < direct < lower*F(1001, 1000)
    return lower


def costs():
    assert tail(N//2, GUARD) > RISK
    assert tail(HIGH, BAND)*(1-F(N//4, PAD)) > RISK
    order = 1 << 19
    fields = progression_primes(order, CAPS[-1])
    assert fields == [q for q in range(order+1, CAPS[-1]+1, order) if strong_prime_check(q)]
    existing = prod([p for p in fields if p <= CAPS[0]][-11:])
    for cap in CAPS:
        top = [p for p in fields if p <= cap][-10:]
        period = prod(top)
        same = (existing+period-1)//period
        extra = (same-1).bit_length()
        smallest = next(p for p in fields if p >= same and p not in top)
        print("Cap and ten k", cap, [p//order for p in top])
        print("Keep period, extra dyadic bits beyond parity, smallest field", same, extra, smallest)
        for base in BASES:
            c = base**4
            assert c%L == 0 and c > 1 << 157
            assert gcd(3*period, c) == 1 and period > 2*N*c
            assert EPS+F(3*(N//4)*(PAD**2+2*PAD), c) < F(1, 2*L)
            sizes = {}
            for bits in (0, 1, 2, 8, 14):
                b = 1 << bits
                if c % (b*L):
                    continue
                markers(c, b, c**2//L**2-b)
                states = (2*BAND+1)*c**2//(4*b*period)+1
                sizes[bits] = states, (states-1).bit_length()
            print("Base, P/C², low bits: (states, extra bits)", base, period/c**2, sizes)
            print("Centered with parity", GUARD*c**2//period+1)
            if base == BASES[-1]:
                signed = prod(min(1 << 32, 2*(3*p//4)+1) for p in top)
                print("Current representative states versus residues", signed/period)
                for bits in (0, 1, 8, 14):
                    extra_states = (2*BAND+1)*c**2//(4*(1 << bits)*signed)+1
                    print("Low bits, extra states with redundant words", bits, extra_states)
                bits = {CAPS[0]: 14, CAPS[1]: 8, CAPS[2]: 1}[cap]
                # Wallis upper bound with pi > 3.14159. Round success up.
                scale = 10**12
                top_mass = F(1+isqrt(scale**2*100000//(314159*(HIGH//2))), scale)
                success = F(N//4, PAD)+top_mass*F(4*(1 << bits)*period, c*c)
                print("Low bits, upper success ppm without extra data",
                      bits, 1+(success*10**6)//1)


def markers(c, b, z):
    """Represent a multiple of b below (C/L)^2 as 258 small pair products."""
    t = c//L
    assert 0 <= z < t*t and z%b == t%b == 0
    w = (t+16*b-1)//(16*b)
    size = b*w
    assert EPS+F(size, c) < F(1, 2*L) and size >= PAD >= b*b
    u, v = divmod(z//b, size)
    assert u < 256*w
    slots = [(b*(v%w), 1), (b*(v//w), w)]
    slots.extend((b*min(w, max(0, u-j*w)), size) for j in range(256))
    assert all(0 <= x <= size and 0 <= y <= size and x%b == 0 for x, y in slots)
    assert sum(x*y for x, y in slots) == z
    return slots


def toy():
    """All signed binomial configurations and all tag images at reduced L."""
    m = 6
    for signs in product((-1, 1), repeat=m):
        dist = Counter(sum(x*s for x, s in zip(row, signs)) + signs.count(-1)
                       for row in product((0, 1), repeat=m))
        assert dist == {i: comb(m, i) for i in range(m+1)}
    checked = 0
    length, t = 8, 8
    spacing = (length*t//2)**2
    for b in (1, 2, 4, 8):
        for s, r, k, j in product((-1, 1), (1, 1-length), range(length), range(length)):
            residues = set()
            for u, v in product(range(length//2), repeat=2):
                high = s*(u-length*int(u+k >= length))*(length//2)
                low = r*(v-length*int(v+j >= length))
                for z in range(0, t*t, b):
                    residues.add(((high+low)*t*t+z)%spacing)
                    checked += 1
            assert residues == set(range(0, spacing, b))
    print("Sign cases, toy tag combinations", 1 << m, checked)


def convolution(d, k):
    n = len(d)
    return sum(d[i]*d[(k-i)%n]*(1 if i <= k else -1) for i in range(n))


def check_digits():
    """Generate two conditional inputs per public table and pad image."""
    slots = 1024
    assert slots//2 > MARKERS
    n = 4*slots
    rng = Random(20261221341)
    pairs = wrong_wrap = changes = 0
    for base in BASES:
        c = base**4
        t = c//L
        for b in (1, 2, 4, 256, 16384):
            if t%b:
                continue
            for trial in range(8):
                draws = [2*rng.randrange(L)+1 for _ in range(n)]
                draws[-1] = 2*L-1 if trial%2 else 1
                pads = [rng.randrange(1, PAD) for _ in range(slots)]
                previous = None
                for copy in range(2):
                    u, v = rng.randrange(L//2), rng.randrange(L//2)
                    z = rng.randrange(t*t//b)*b
                    tags = [(u*t, c//2), (v*t, t)] + markers(c, b, z)
                    x = [0]*n
                    for i in range(slots):
                        if 1 <= i <= MARKERS:
                            x[4*i], x[n-1-4*i] = tags[i-1]
                        else:
                            x[4*i] = rng.randrange(2)*(c//2)
                            x[n-1-4*i] = c//2
                    g = [(2*L*y+c*r)//(2*L*c) for y, r in zip(x, draws)]
                    for i, pad in enumerate(pads):
                        x[4*i+1] = pad-g[4*i]
                    assert all(0 <= x[4*i+1] < PAD for i in range(slots))
                    for y, r, carry in zip(x, draws, g):
                        remainder = 2*L*y+c*r-carry*(2*L*c)
                        assert min(remainder, 2*L*c-remainder)*EPS.denominator > EPS.numerator*2*L*c
                    d = [x[i]-c*g[i]+g[i-1] for i in range(n)]
                    d[0] -= 2*g[-1]
                    assert d[1::4] == pads and not any(d[2::4])
                    last, prior, slope = (convolution(d, n-j) for j in (1, 2, 3))
                    offset = sum((g[4*i-1] if i else -g[-1])*d[n-1-4*i] for i in range(slots))
                    high = sum((x[4*i]-c*g[4*i])*d[n-1-4*i]
                               for i in range(slots) if i == 0 or i > MARKERS)
                    assert high % (c**2//4) == 0
                    tag = (u-L*g[4])*t*d[n-5]+(v-L*g[8])*t*d[n-9]+z
                    assert last == 2*(offset+high+tag)
                    if g[-1]:
                        assert last != 2*(offset+high+tag+2*d[-1])
                        wrong_wrap += 1
                    fixed = sum(d[i]*d[(n-2-i)%n]*(1 if i < n-1 else -1)
                                for i in range(3, n, 4))
                    assert fixed%c == 0 and 0 <= prior-fixed < slots*PAD**2
                    for a in (1, 3):
                        q = F(a*prior, c)+F(a*slope, c*c)+F(draws[n-2], 2*L)
                        assert a*fixed//c == (q-EPS)//1 == (q+EPS)//1
                    public = [y%b for y in d], d[1::4], d[3::4], offset, prior
                    if copy:
                        assert previous == public and old != last
                        changes += (old_input != x[1::4])
                        pairs += 1
                    previous, old, old_input = public, last, x[1::4]
    assert changes == pairs == wrong_wrap
    print("Paired public snapshots, wrong wraps, exposed raw pads", pairs, wrong_wrap, changes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    costs()
    toy()
    check_digits()
