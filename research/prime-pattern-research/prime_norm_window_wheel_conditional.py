"""Fixed small-wheel class, conditional support and wrapped pair checks."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import gcd, isqrt

from flint import arb, ctx


ctx.prec = 180
R = 166096404
A = 110730965
H = 2*R+1
Y = 105250000
P_MIN = 48397931
P_MAX = 49000000
M_MIN = 221461819
M_MAX = M_MIN+19
J_MIN = M_MIN-P_MAX
J_MAX = M_MAX-P_MIN
DELTA = arb("1.067")
LOG2 = arb(2).log()
RATE_LOW = arb(14288242377)/10**17
RATE_HIGH = arb(14288242912)/10**17


def physical():
    factor = 524287
    assert all(factor % p for p in range(2, isqrt(factor)+1))
    assert 2**18 < factor == 2**19-1 < 2**25
    assert 151846106 < M_MIN
    assert 2*R-A-M_MIN == 24 and 2*R-A-M_MAX == 5
    assert (pow(2, 2*R, 72)+1+3*pow(2, A, 72)) % 72 == 17
    assert 18*pow(2, A, 72) % 72 == 0
    assert arb(18)/32+arb(2)**-100 < arb(".57")
    assert A+5+P_MAX < R-60
    upper_log = (arb(4602886202985299+3982565)/2**56)*(1+arb(2)**-25)
    assert upper_log.exp() < DELTA
    assert RATE_HIGH*H*LOG2/3 < 11
    # Normalized vertical exponent after charging all finite corrections.
    sigma = Fraction(1, 2)+Fraction(1, 2048)
    vertical = 2*R*sigma + 6046254 + 260 - J_MIN
    assert vertical < -156000
    assert 2**232 * 200 * 33 * 2 * 2 < 2**260
    assert arb(2)**-89 * arb(".0005") + 2*arb(2)**-1000 < arb(2)**-90
    logx = 2*R*LOG2
    m_min = arb(".9999920221175")-arb(2)**-410
    m_max = arb(".9999920221636")+arb(2)**-410
    low = 2*(RATE_LOW*H*LOG2*m_min/(arb.pi()*(logx+34))).sqrt()-arb(2)**-90
    high = 2*(RATE_HIGH*H*LOG2*m_max*(arb(1)/Y).exp()/(arb.pi()*logx)).sqrt()+arb(2)**-90
    assert arb(".00042652324029") < low < high < arb(".00042652328181")
    error = DELTA*arb(2)**(R+32-J_MIN)
    p_low = RATE_LOW*(1-arb("1e-6"))
    assert RATE_LOW-error > p_low > arb(2)**-23
    assert RATE_HIGH*H/(2*R)+error < RATE_HIGH*(1+arb("1e-6"))
    false = (RATE_HIGH*H/((2*R-120)*2**25) + 43*error
             + DELTA*(arb(2)**-60+arb(2)**(R+1-J_MIN)))
    assert false < RATE_HIGH*arb(2)**-23
    assert 2*high-p_low < arb(".000852903681720")
    guard = DELTA*arb(2)**(H-3*A)*(1+arb(2)**(A-1-J_MIN))
    assert 2**24*(guard+arb(2)**-86) < arb(2)**-60
    print("vertical exponent", vertical, "occupancy", low, high)
    print("false, guard, capped mean", false, guard, 2*high-p_low)


def digits():
    assert J_MIN > P_MAX
    assert 19*11 < 24*9
    assert 9 < 2**(2*R-A-1-M_MAX)
    assert Fraction(38, 9)+Fraction(19, 256) < 5 and J_MIN-P_MAX > 8
    def excess(width):
        return isqrt(100*width)+1

    length = M_MAX+1
    split = excess(J_MAX)+excess(P_MAX)
    overlap = excess(length+2*P_MAX)
    assert 2**24*DELTA*7*arb(-200).exp() < arb(2)**-259
    assert overlap < split
    for kind, margin in (("split", split), ("overlap", overlap)):
        cap = length//2+margin+6
        delta = cap-110880932
        proof = 2*(1+(2*R-1)*arb(".0066899224"))+cap*arb(".005")
        print(kind, "margin, cap, additional seconds, both powers",
              margin, cap, delta/200, proof)


def raw():
    p_min = arb(13404079617)/10**17
    p_max = arb(13404080092)/10**17
    mean_min = arb(".9999847023904")-arb("1e-29")
    mean_max = arb(".9999847024338")+arb("1e-29")
    logx = 2*R*LOG2
    low = 2*(p_min*H*LOG2*mean_min/(arb.pi()*(logx+34))).sqrt()-arb(2)**-90
    high = 2*(p_max*H*LOG2*mean_max*(arb(2)**-25).exp()/(arb.pi()*logx)).sqrt()+arb(2)**-90
    assert low < high < arb(".000414")
    error = arb(2)**(R+32-J_MIN)
    assert p_min-error > p_min*(1-arb("1e-6")) > arb(2)**-23
    assert p_max*H/(2*R)+error < p_max*(1+arb("1e-6"))
    false = (p_max*H/((2*R-120)*2**25)+43*error
             +arb(2)**-60+arb(2)**(R+1-J_MIN))
    assert false < p_max*arb(2)**-23
    assert 4*(25*LOG2+2)/(arb(".98")*arb(2)**arb("24.5")) < arb(".001")
    print("raw occupancy", low, high)
    print("raw false, capped mean", false, 2*high-p_min*(1-arb("1e-6")))


def tiny_classes():
    classes = labels = guard_hits = bad_filter = 0
    # Each wheel has a lower prime repeated in the lift length.
    for small, upper, repeated in ((5, 7, 5), (35, 11, 7), (55, 13, 11)):
        length = upper*repeated**2
        s, d = length.bit_length()-1, small.bit_length()
        assert s > d
        for a in (5, 7):
            step = 2**a
            x = 2**(2*a+2)
            for c in range(small):
                base = x+1+step*(3+18*c)
                if gcd(base, small) != 1:
                    continue
                classes += 1
                allowed = set()
                low, high, top = Counter(), Counter(), Counter()
                hits = 0
                for v in range(length):
                    u = c+small*v
                    label = x+1+step*(3+18*u)
                    assert label == base+18*step*small*v
                    if gcd(label, small*upper) == 1:
                        allowed.add(v)
                        bad_filter += v % repeated == 0
                    word = 1+9*u
                    low[word % 2**s] += 1
                    high[(word >> d) % 2**s] += 1
                    top[(word >> s) % 2**d] += 1
                    assert word >> (s+d) < 18
                    assert ((label-1)//step) % step == (1+2*word) % step
                    hits += (1+2*word) % step <= 8
                assert max(low.values())*2**s <= 2*length
                assert max(high.values())*2**s < 24*length
                assert max(top.values())*2**d < 5*length
                assert hits*step <= 8*(length+step//2)
                forbidden = -base*pow(18*step*small, -1, upper) % upper
                mixed = {i+upper*j for i in range(upper) if i != forbidden
                         for j in range(repeated**2)}
                assert allowed == mixed and len(allowed) == length*(upper-1)//upper
                labels += length
                guard_hits += hits
    assert bad_filter and guard_hits
    print("tiny classes, labels, guard hits, wrong-filter losses",
          classes, labels, guard_hits, bad_filter)


def affine_pairs():
    length = 5*7
    flags = [(v % 7 != 2, (2*v+1).bit_count() >= 3) for v in range(length)]
    marginal = Counter(flags)
    checked = 0
    for i, j in combinations(range(5), 2):
        observed = Counter(((a+i*b) % length, (a+j*b) % length)
                           for a, b in product(range(length), repeat=2))
        assert len(observed) == length**2 and max(observed.values()) == 1
        pairs = Counter((flags[v], flags[w]) for v, w in observed)
        assert all(pairs[x, y] == marginal[x]*marginal[y]
                   for x, y in product(marginal, repeat=2))
        checked += 1
    bad = {(a, (a+5*b) % length) for a, b in product(range(length), repeat=2)}
    assert len(bad) == length**2//5
    # Conditioning all three ranks to pass removes a pair with passing endpoints.
    assert flags[1][0] and flags[3][0] and not flags[2][0]
    assert all((a+(a+2*b)) % length == 2*((a+b) % length) % length
               for a, b in product(range(length), repeat=2))
    print("unit pairs, nonunit support", checked, len(bad))


if __name__ == "__main__":
    physical()
    raw()
    digits()
    tiny_classes()
    affine_pairs()
